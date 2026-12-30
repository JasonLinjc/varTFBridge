"""Assemble method-specific genetic, motif and liver target evidence."""
import csv
import gzip
import hashlib
import json
import re
import sys
from collections import Counter,defaultdict
from pathlib import Path

from helpers import BASE,read,write

PROJECT=Path("/__vartfbridge__/work/varTFBridge")
CELL=PROJECT/'foodie_three_cell_20261020'
GTF=BASE/'databases/gencode/v49_hg38/gencode.v49.annotation.gtf'


def gzread(path):
    with gzip.open(path,'rt') as f:return list(csv.DictReader(f,delimiter='\t'))


def main(root):
    hits=read(root/'snapshot/footprint_hits.tsv')
    unique={r['variant_key']:r for r in hits}
    expr={r['gene_id']:r for r in gzread(PROJECT/'foodie_bulk_network_v1_20261021/results/scaffold/HepG2.gene_expression.tsv.gz')}
    symbols=defaultdict(set)
    with GTF.open() as f:
        for line in f:
            if line.startswith('#'):continue
            r=line.rstrip().split('\t')
            if r[2]!='gene':continue
            a=dict(re.findall(r'(\w+) "([^"]+)"',r[8]))
            symbols[a['gene_name']].add(a['gene_id'].split('.')[0])
    def expression(symbol=None,gid=None):
        ids={gid.split('.')[0]} if gid else symbols.get(symbol,set())
        records=[expr[x] for x in ids if x in expr]
        if not records:return None,None
        return tuple(sum(float(x[k]) for x in records) for k in ('rep1','rep2'))
    motifs=defaultdict(list)
    annotated=[]
    for r in read(root/'motif/passing_motifs.tsv'):
        if r['raw_contained']!='True':continue
        components=r['tf'].split('::')
        levels=[expression(symbol=x) for x in components]
        supported='Homo sapiens' in r['species'] and all(a is not None and a>=1 and b>=1 for a,b in levels)
        r=dict(r,TF_expression_rep1=';'.join('NA' if a is None else str(a) for a,b in levels),
               TF_expression_rep2=';'.join('NA' if b is None else str(b) for a,b in levels),human_TF_expressed_both=supported)
        annotated.append(r);motifs[r['variant_key']].append(r)
    write(root/'motif/passing_motifs_expression.tsv',annotated,list(read(root/'motif/passing_motifs.tsv')[0]) + ['TF_expression_rep1','TF_expression_rep2','human_TF_expressed_both'] if annotated else ['variant_key','tf','profile','human_TF_expressed_both'])
    targets=defaultdict(list)
    provenance=[]
    for accession in ('ENCFF775WBY','ENCFF960GTR'):
        path=CELL/'resources_v2/input'/f'{accession}.bed.gz'
        metadata=json.loads((CELL/'resources_v2/metadata'/f'{accession}.json').read_text())
        assert metadata['assembly']=='GRCh38' and metadata['status']=='released'
        assert any('HepG2' in x and 'DNaseOnly' in x for x in metadata['aliases'])
        assert hashlib.md5(path.read_bytes()).hexdigest()==metadata['md5sum']
        provenance.append(dict(accession=accession,path=str(path),md5=metadata['md5sum'],aliases=metadata['aliases']))
        by_chr=defaultdict(list)
        for v,r in unique.items():by_chr[r['chrom']].append((v,int(r['pos'])-1))
        for e in gzread(path):
            for v,p in by_chr.get(e['#chr'],[]):
                if int(e['start'])<=p<int(e['end']):
                    a,b=expression(gid=e['TargetGeneEnsemblID'])
                    targets[v].append(dict(gene=e['TargetGene'],gene_id=e['TargetGeneEnsemblID'].split('.')[0],
                                           re2g_accession=accession,re2g_score=e['Score'],cre=e['name'],
                                           cre_start0=e['start'],cre_end0=e['end'],target_tss=e['TargetGeneTSS'],
                                           target_tpm_rep1=a,target_tpm_rep2=b,target_expressed_both=a is not None and a>=1 and b>=1))
    eqtl=defaultdict(list)
    for r in read(root/'targets/liver_exact_all_genes.tsv'):
        eqtl[(r['variant_id'],r['gene_id'].split('.')[0])].append(r)
    scope=defaultdict(list)
    for r in read(root/'targets/transcript_scope.tsv'):scope[r['variant_key']].append(r)
    cached_coloc=read(PROJECT/'rs12740374_liver_coloc_motif_20261113/coloc_susie.tsv')
    chains=[]
    for h in hits:
        v=h['variant_key']
        mm=motifs.get(v,[])
        human=[r for r in mm if r['human_TF_expressed_both']]
        genic=scope.get(v,[])
        cds=any(r['feature']=='CDS' for r in genic)
        utr=sorted({r['gene'] for r in genic if r['feature']=='UTR'})
        for e in targets.get(v,[{}]):
            gene=e.get('gene','')
            q=eqtl.get((v,e.get('gene_id','')),[])
            significant=any(r['liver_significant']=='True' for r in q)
            relevant=[r for r in cached_coloc if h['rsid']=='rs12740374' and r['trait']==h['trait'] and r['gene']==gene
                      and r['p12']=='1e-05' and r['gwas_focal_cs']=='TRUE' and r['eqtl_focal_cs']=='TRUE']
            coloc=max((float(r['PP.H4.abf']) for r in relevant),default=None)
            expressed=e.get('target_expressed_both',False)
            if cds:tier='coding_transcript_overlap_requires_scope_review'
            elif human and expressed and coloc is not None and coloc>=.8:tier='motif_target_and_liver_coloc_supported'
            elif human and expressed and significant:tier='motif_target_and_liver_eqtl_supported_coloc_pending'
            elif human and expressed:tier='motif_and_expressed_target_prediction_liver_genetics_unresolved'
            elif mm and expressed:tier='sequence_motif_and_target_prediction_TF_identity_or_expression_unresolved'
            elif mm:tier='motif_supported_target_unresolved'
            elif expressed:tier='target_prediction_motif_unresolved'
            else:tier='footprint_only_or_incomplete_chain'
            summary=dict(h,**e,tier=tier,strict_raw_motif_count=len(mm),
                         strict_raw_motif_TFs=';'.join(sorted({r['tf'] for r in mm})),
                         expressed_human_motif_TFs=';'.join(sorted({r['tf'] for r in human})),
                         motif_profiles=';'.join(sorted({r['profile'] for r in mm})),
                         TF_binding_status='sequence_prediction_only; no_new_occupancy_or_allele_specific_binding_test',
                         liver_eqtl_tested=bool(q),liver_eqtl_significant=significant,
                         liver_eqtl_p=min((float(r['pval_nominal']) for r in q),default=None),
                         liver_eqtl_slope=';'.join(r['slope'] for r in q),
                         liver_coloc_H4_cached=coloc,liver_coloc_status='cached_coloc_susie' if relevant else 'not_newly_assessed',
                         any_CDS_overlap=cds,UTR_gene_competitors=';'.join(utr),
                         competing_target_genes=';'.join(sorted({x['gene'] for x in targets.get(v,[]) if x['gene']!=gene})),
                         interpretation='screening_candidate; motif and rE2G are predictions; preserve regional QC and alternative targets')
            chains.append(summary)
    assert len(chains)==len({(r['panel'],r['trait'],r['locus_id'],r['variant_key'],r.get('gene_id',''),r.get('re2g_accession',''),r.get('cre','')) for r in chains})
    write(root/'candidate_chains.tsv',chains)
    report=[]
    for v,h in sorted(unique.items()):
        sub=[r for r in chains if r['variant_key']==v]
        report.append(dict(variant_key=v,rsid=h['rsid'],traits=';'.join(sorted({r['trait'] for r in sub})),
                           max_usable_susie_pip=max((float(r['susie_pip']) for r in sub if r['susie_usable']=='True'),default=None),
                           max_usable_finemap_pip=max((float(r['finemap_pip']) for r in sub if r['finemap_usable']=='True'),default=None),
                           strict_motif_TFs=sub[0]['strict_raw_motif_TFs'],expressed_human_TFs=sub[0]['expressed_human_motif_TFs'],
                           targets=';'.join(sorted({r.get('gene','') for r in sub if r.get('gene')})),
                           significant_liver_eqtl_targets=';'.join(sorted({r.get('gene','') for r in sub if r['liver_eqtl_significant']})),
                           best_liver_coloc_H4=max((r['liver_coloc_H4_cached'] for r in sub if r['liver_coloc_H4_cached'] is not None),default=None),
                           any_CDS_overlap=any(r['any_CDS_overlap'] for r in sub),tiers=';'.join(sorted({r['tier'] for r in sub}))))
    write(root/'variant_summary.tsv',report)
    receipt=dict(variant_count=len(unique),chain_rows=len(chains),tier_counts=dict(Counter(r['tier'] for r in chains)),
                 significant_liver_eqtl_chain_rows=sum(r['liver_eqtl_significant'] for r in chains),
                 genic_scope='GENCODE v49 all transcripts; any CDS overlap retained for review; UTR mechanisms preserved',
                 re2g_provenance=provenance,new_AI_predictions=0,new_fine_mapping_fits=0)
    (root/'evidence_summary.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2),flush=True)


if __name__=='__main__':main(Path(sys.argv[1]))
