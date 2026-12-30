"""Add scope annotations to every frozen K562 candidate without changing QC."""
import bisect
import csv
import gzip
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd
from pyfaidx import Fasta

B=Path('/__vartfbridge__/work/varTFBridge')
O=B/'k562_noncoding_scope_audit_20261102/attempt2'
GTF=Path('/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.annotation.gtf')
PFM=Path('/__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt')


def read(p):return pd.read_csv(p,sep='\t',dtype=str,keep_default_na=False)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def save(n,x):(O/n).write_text(json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
def joined(x):return ';'.join(sorted({str(v) for v in x if str(v)}))
def num(x):
    try:return float(x)
    except (ValueError,TypeError):return 0.0


def main():
    O.mkdir(exist_ok=False)
    paths={
      'chains':B/'candidate_finemap_panel_20261102/all_component_chain_review.tsv.gz',
      'coverage':B/'foodie_erythroid14_projection_20261022/results/ai_coverage/candidate_cell_coverage.tsv.gz',
      'genetics':B/'candidate_finemap_panel_20261102/all_projection_eligibility.tsv.gz',
      'footprints':B/'foodie_three_cell_20261020/input/K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz',
      'public_chip':B/'foodie_p1_luciferase_review_20261022/public_chip_metadata.json'}
    hashes={str(p):sha(p) for p in paths.values()}
    allchains=read(paths['chains']);chains=allchains[allchains.cell.eq('K562')].copy().reset_index(drop=True)
    coverage=read(paths['coverage']);coverage=coverage[coverage.cell.eq('K562')].copy()
    union=pd.concat([coverage[['variant_key','rsid']],chains[['variant_key','rsid']]]).drop_duplicates('variant_key')
    original=chains.copy(); variants={}; bychrom=defaultdict(list)
    fa=Fasta('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa',as_raw=True,sequence_always_upper=True)
    for row in union.itertuples():
        c,p,change=row.variant_key.split(':');ref,alt=change.split('>');start=int(p)-1
        v=dict(variant_key=row.variant_key,rsid=row.rsid,chrom='chr'+c,start0=start,end0=start+len(ref),ref=ref,alt=alt,
               is_SNV=len(ref)==len(alt)==1,reference_match=str(fa['chr'+c][start:start+len(ref)])==ref,
               features=[],splice=[],raw_FP_ids=[])
        variants[row.variant_key]=v;bychrom['chr'+c].append((start,row.variant_key))
    fa.close()
    for c in bychrom:bychrom[c].sort()
    starts={c:[x[0] for x in vv] for c,vv in bychrom.items()}
    maxref=max(len(v['ref']) for v in variants.values())
    def overlapping(c,s,e,pad=0):
        a=bychrom.get(c,[]);ps=starts.get(c,[])
        for _,k in a[bisect.bisect_left(ps,s-maxref-pad):bisect.bisect_left(ps,e+pad)]:
            v=variants[k]
            if v['start0']<e+pad and s-pad<v['end0']:yield v
    fp=read(paths['footprints'])
    for f in fp.itertuples():
        for v in overlapping(f.Chrom,int(f.Start),int(f.End)):
            if int(f.Start)<=v['start0'] and v['end0']<=int(f.End):v['raw_FP_ids'].append(f.footprint_id)
    # Inspect all annotated transcripts; an alternative coding transcript is not ignored.
    txbounds={};gtfhash=hashlib.sha256()
    with GTF.open('rb') as f:
        for raw in f:
            gtfhash.update(raw)
            if raw.startswith(b'#'):continue
            fields=raw.rstrip().split(b'\t',8)
            chrom=fields[0].decode()
            if chrom not in bychrom:continue
            feature=fields[2].decode()
            if feature not in ['transcript','exon','CDS','UTR','start_codon','stop_codon']:continue
            s,e=int(fields[3])-1,int(fields[4]);attr=dict(re.findall(r'(\w+) "([^"]*)"',fields[8].decode()))
            tx=attr.get('transcript_id','')
            if feature=='transcript':txbounds[tx]=(s,e);continue
            near=list(overlapping(chrom,s,e,8 if feature=='exon' else 0))
            if not near:continue
            rec=dict(feature=feature,start0=s,end0=e,strand=fields[6].decode(),gene=attr.get('gene_name',attr.get('gene_id','')),
                     gene_type=attr.get('gene_type',''),transcript=tx,tags=re.findall(r'tag "([^"]*)"',fields[8].decode()))
            for v in near:
                if v['start0']<e and s<v['end0']:v['features'].append(rec)
                if feature=='exon':
                    bounds=txbounds.get(tx)
                    if bounds is None:
                        v['splice'].append(dict(status='transcript_boundary_unresolved',**rec));continue
                    for edge,inner in [(s, s!=bounds[0]),(e,e!=bounds[1])]:
                        if not inner:continue
                        if edge==s:canonical=(s-2,s);region=(s-8,s+3)
                        else:canonical=(e,e+2);region=(e-3,e+8)
                        if v['start0']<region[1] and region[0]<v['end0']:
                            v['splice'].append(dict(status='canonical_splice_dinucleotide' if v['start0']<canonical[1] and canonical[0]<v['end0'] else 'splice_region_window',edge0=edge,**rec))
    print('ANNOTATED',len(variants),flush=True)
    widths={};current=None
    for line in PFM.read_text().splitlines():
        if line.startswith('>'):current=line[1:].split()[0]
        elif line.startswith('A'):widths[current]=len(re.findall(r'[\d.]+',line[1:]))
    geometries=[];qualified=defaultdict(set)
    for row in chains.itertuples():
        v=variants[row.variant_key];w=widths.get(row.selected_motif_id)
        geometry=False;start=end=None
        if v['is_SNV'] and w and row.center_offset:
            left=v['start0']+num(row.center_offset)-(w-1)/2
            if left.is_integer():
                start=int(left);end=start+w;geometry=start<=v['start0']<end
        direct=row.footprint_id in v['raw_FP_ids']
        expressed=num(row.tf_tpm_rep1)>=1 and num(row.tf_tpm_rep2)>=1
        passed=direct and geometry and expressed and row.motif_screen_pass=='True'
        if passed:qualified[row.variant_key].add(row.tf_component)
        geometries.append(dict(scope_direct_FP=direct,scope_motif_spans_SNP=geometry,scope_TF_expressed_both=expressed,
                               scope_TF_hypothesis_usable=passed,scope_motif_start0=start,scope_motif_end0=end))
    for col in geometries[0]:chains[col]=[g[col] for g in geometries]
    # Rescan the same publicly verified selected ChIP collection for all variants.
    public=json.loads(paths['public_chip'].read_text())['records']
    pub={x['file']:x for x in public if x.get('status')=='released' and x.get('assembly')=='GRCh38' and x.get('biosample')=='K562'}
    chiproot=Path('/__vartfbridge__/shared/TFBS_calling_benchmarking/chip_seq/K562_narrowPeak')
    metadata=list(csv.DictReader((chiproot/'K562_ChIP_narrowPeak_metadata.tsv').open(),delimiter='\t'))
    hits=[];tested=[];missing=[]
    for m in metadata:
        if m['file_accession'] not in pub:continue
        p=chiproot/m['award_rfa']/f"{m['tf_name']}_{m['experiment_accession']}_{m['file_accession']}.bed.gz"
        if not p.exists():missing.append(str(p));continue
        assert hashlib.md5(p.read_bytes()).hexdigest()==m['md5sum']==pub[m['file_accession']]['md5sum']
        tested.append(dict(tf=m['tf_name'],file=m['file_accession'],md5=m['md5sum'],path=str(p)))
        with gzip.open(p,'rt') as f:
            for line in f:
                a=line.split('\t');s,e=int(a[1]),int(a[2])
                for v in overlapping(a[0],s,e):
                    if s<=v['start0'] and v['end0']<=e:
                        hits.append(dict(variant_key=v['variant_key'],rsid=v['rsid'],tf=m['tf_name'],file=m['file_accession'],experiment=m['experiment_accession'],start0=s,end0=e,
                                         matches_usable_motif=m['tf_name'] in qualified[v['variant_key']]))
    pd.DataFrame(hits).to_csv(O/'selected_chip_overlaps.tsv',sep='\t',index=False)
    save('chip_coverage.json',dict(tested_files=tested,missing_files=missing,scope='Frozen public-verified K562 GRCh38 collection; absence is not absence of binding; no allele-specific ChIP assertion'))
    genetics=read(paths['genetics']);genetics=genetics[genetics.cell.eq('K562')]
    variantrows=[]
    for key,v in variants.items():
        ch=chains[chains.variant_key.eq(key)];gg=genetics[genetics.variant_key.eq(key)];usable=ch[ch.scope_TF_hypothesis_usable]
        coding=any(f['feature'] in ['CDS','start_codon','stop_codon'] for f in v['features'])
        reasons=[]
        if not v['reference_match']:state='pending';reasons.append('reference_mismatch')
        elif not v['is_SNV']:state='pending';reasons.append('indel_changed_bases_breakpoint_and_motif_need_review')
        elif coding:state='excluded';reasons.append('CDS_or_start_stop_overlap_any_GENCODE_transcript')
        elif not v['raw_FP_ids']:state='excluded';reasons.append('no_direct_frozen_K562_FOODIE_overlap')
        elif v['splice']:state='pending';reasons.append('splice_competition_requires_review')
        elif usable.empty:state='pending';reasons.append('TF_expression_motif_geometry_or_existing_motif_screen_gap')
        else:state='in_scope';reasons.append('direct_FP_noncoding_expressed_SNP_spanning_TF_hypothesis')
        tiers=joined(ch.primary_ordinary_priority)
        tier='P1' if 'P1' in tiers else 'P2' if 'P2' in tiers else 'P3' if 'P3' in tiers else 'unassigned_or_outside_ordinary'
        vh=[h for h in hits if h['variant_key']==key];supported=sorted({h['tf'] for h in vh if h['matches_usable_motif']})
        joint=[];fine=[]
        for r in gg.itertuples():
            f,g=num(r.ordinary_finemap_eligible_pip),num(r.ordinary_gctb_eligible_pip)
            if f>=.5 and g>=.5:joint.append(r.trait)
            if f>=.5:fine.append(r.trait)
        utr=any(f['feature']=='UTR' for f in v['features'])
        nc_exon=any(f['feature']=='exon' and f['gene_type']!='protein_coding' for f in v['features'])
        variantrows.append(dict(variant_key=key,rsid=v['rsid'],scope_state=state,scope_reasons=';'.join(reasons),
             original_best_ordinary_tier=tier,original_all_ordinary_tiers=tiers,original_all_tiers=joined(ch.priority),
             raw_FP_ids=';'.join(v['raw_FP_ids']),reference_match=v['reference_match'],is_SNV=v['is_SNV'],
             coding_overlap=coding,UTR_overlap=utr,noncoding_exon_overlap=nc_exon,splice_flags=joined(s['status'] for s in v['splice']),
             annotated_genes=joined(f['gene'] for f in v['features']),usable_TF_components=';'.join(sorted(qualified[key])),
             motif_origins=joined(usable.origin),candidate_genes=joined(usable.target_gene_symbol),
             verified_selected_ChIP_matching_TFs=';'.join(supported),other_peak_TFs=joined(h['tf'] for h in vh if not h['matches_usable_motif']),
             ChIP_scope='selected_collection_only_not_allele_specific',
             same_trait_dual_ge05_traits=';'.join(sorted(set(joint))),finemap_ge05_traits=';'.join(sorted(set(fine))),
             genetic_eligibility_rows=len(gg),ai_status=joined(ch.ai_status),ai_direction=joined(ch.ai_direction),
             AI_models=joined(ch.ai_models),original_genetic_QC_preserved=True,
             RNA_competing_mechanism_flag=utr or nc_exon,
             experimental_status='eligible_for_prioritization_not_validated' if state=='in_scope' else 'not_in_current_primary_panel'))
    review=pd.DataFrame(variantrows)
    lookup=review.set_index('variant_key')
    for col in ['scope_state','scope_reasons','coding_overlap','UTR_overlap','splice_flags','verified_selected_ChIP_matching_TFs']:
        chains['audit_'+col]=chains.variant_key.map(lookup[col])
    chains.to_csv(O/'all_K562_component_chains_scope_overlay.tsv.gz',sep='\t',index=False)
    assert read(O/'all_K562_component_chains_scope_overlay.tsv.gz')[list(original.columns)].equals(original)
    review.to_csv(O/'all_K562_variant_scope.tsv',sep='\t',index=False)
    genetics.to_csv(O/'all_K562_original_genetic_QC.tsv.gz',sep='\t',index=False)
    save('variant_consequence_details.json',list(variants.values()))
    # Transparent shortlist gates, not a new score; retains genetic warnings.
    eligible=review[review.scope_state.eq('in_scope')].copy()
    eligible['panel_stratum']=eligible.apply(lambda r:'A_TF_peak_plus_same_trait_dual' if r.verified_selected_ChIP_matching_TFs and r.same_trait_dual_ge05_traits else 'B_same_trait_dual_TF_hypothesis' if r.same_trait_dual_ge05_traits else 'C_genetics_or_binding_followup',axis=1)
    eligible=eligible.sort_values(['panel_stratum','original_best_ordinary_tier','RNA_competing_mechanism_flag','rsid'])
    eligible.to_csv(O/'in_scope_experimental_review.tsv',sep='\t',index=False)
    eligible.head(40).to_csv(O/'bounded_panel_top40.tsv',sep='\t',index=False)
    stats=review.groupby(['original_best_ordinary_tier','scope_state']).size().unstack(fill_value=0).to_dict('index')
    assert len(review)==review.variant_key.nunique()==len(union)
    assert lookup.loc['19:12885686:A>G','scope_state']=='excluded'
    assert all(sha(Path(p))==h for p,h in hashes.items())
    save('summary.json',dict(universe=len(review),with_chain=chains.variant_key.nunique(),chain_rows=len(chains),
       state_counts=review.scope_state.value_counts().to_dict(),best_ordinary_tier_by_state=stats,
       P1_P2_unique=int(review.original_best_ordinary_tier.isin(['P1','P2']).sum()),
       tested_chip_files=len(tested),direct_ChIP_allelic_identity_confirmed=False,
       no_new_genetic_QC_thresholds=True,source_hashes=hashes,gtf_sha256=gtfhash.hexdigest(),
       original_chain_columns_roundtrip_equal=True,original_sources_unchanged=True,
       interpretation='In scope means compatible TF-related noncoding hypothesis, not established TF identity or experimental success. UTR retained with RNA warning; splice regions/indels pending; fixed ChIP cache incomplete.'))
    print(review.scope_state.value_counts().to_dict(),flush=True)
    print(eligible[['rsid','original_best_ordinary_tier','panel_stratum','verified_selected_ChIP_matching_TFs','same_trait_dual_ge05_traits','UTR_overlap']].head(25).to_string(index=False),flush=True)


if __name__=='__main__':main()
