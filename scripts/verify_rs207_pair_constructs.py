"""Frozen-reference sequence, GENCODE and JASPAR audit for the two-SNP locus."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta

from run_motif_perturbation_pilot import load_pwms, score_batch, score_scalar, reverse_complement
from gtf_features import gtf_record

B = Path('/__vartfbridge__/work/varTFBridge')
R = B / 'rs207_pair_ai_constructs_20261102'
GTF = Path('/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.annotation.gtf')
PFM = Path('/__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt')
FA = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')


def h(s):
    return hashlib.sha256(s.encode()).hexdigest()


def save(p, x):
    p.write_text(json.dumps(x, indent=2, ensure_ascii=False, allow_nan=False) + '\n')


def main():
    out = R / 'construct_audit'
    out.mkdir(exist_ok=False)
    pair = json.loads((B / 'candidate_finemap_panel_20261102/pair_FOODIE_motif_AI_comparison.json').read_text())
    identity_path = B / 'foodie_erythroid14_projection_20261022/projection/identity/motif_identity.tsv'
    identity = pd.read_csv(identity_path, sep='\t', keep_default_na=False)
    ids = identity.loc[identity.identity_status.eq('resolved')]
    pwms = load_pwms(PFM, set(ids.motif_id))
    meta = ids.set_index('motif_id').to_dict('index')
    fa = Fasta(str(FA), as_raw=True, sequence_always_upper=True)
    variants, scores = [], []
    for entry in pair:
        key = entry['variant_key']; chrom, pos, alleles = key.split(':')
        pos0 = int(pos) - 1; ref, alt = alleles.split('>')
        edges = entry['overlapping_network_CREs']
        intervals = {(int(e['element_start']), int(e['element_end'])) for e in edges}
        assert len(intervals) == 1
        start, end = intervals.pop()
        seq = fa['chr'+chrom][start:end]; off = pos0-start
        assert seq[off] == ref and set(seq) <= set('ACGT') and len(seq) == end-start
        alternate = seq[:off]+alt+seq[off+1:]
        assert sum(a != b for a, b in zip(seq, alternate)) == 1
        context = fa['chr'+chrom][pos0-100:pos0+101]
        v = dict(rsid=entry['rsid'], variant_key=key, chrom='chr'+chrom, pos1=int(pos), ref=ref, alt=alt,
                 start0=start, end0=end, length=end-start, snp_position1_forward=off+1,
                 snp_position1_reverse=end-start-off, reference_sequence=seq, alternate_sequence=alternate,
                 reference_sha256=h(seq), alternate_sha256=h(alternate),
                 network_targets=edges, raw_footprints=entry['raw_K562_FOODIE_overlaps'],
                 atg_positions1={s:[i+1 for i in range(len(q)-2) if q[i:i+3]=='ATG']
                                 for s,q in [('forward',seq),('reverse',reverse_complement(seq))]})
        variants.append(v)
        for motif, pwm in pwms.items():
            vals = score_batch([context], [alt], pwm)[0]
            np.testing.assert_allclose(vals, score_scalar(context, alt, pwm), atol=1e-10, rtol=0)
            width = len(pwm); left = int(pos0+vals[4]-(width-1)/2); right = left+width
            a = fa[v['chrom']][left:right]; b = a[:pos0-left]+alt+a[pos0-left+1:]
            if vals[5]: a,b = reverse_complement(a),reverse_complement(b)
            # Direct genomic alignment reconstruction independently verifies offset/strand.
            direct = [sum(pwm[i,'ACGT'.index(base)] for i,base in enumerate(s)) for s in [a,b]]
            np.testing.assert_allclose(direct, vals[:2], atol=1e-10, rtol=0)
            scores.append(dict(rsid=v['rsid'], variant_key=key, motif_id=motif,
                               human_tf_symbols=meta[motif]['human_tf_symbols'],
                               ref_score=float(vals[0]),alt_score=float(vals[1]),delta=float(vals[2]),
                               modulation=float(vals[3]),binding_fraction=max(0,float(max(vals[:2])/pwm.max(axis=1).sum())),
                               start0=left,end0=right,strand='-' if vals[5] else '+',
                               motif_ref=a,motif_alt=b,complete_in_fragment=start<=left and right<=end,
                               overlaps_raw_footprint=any(int(f['Start'])<right and left<int(f['End']) for f in v['raw_footprints']),
                               evidence_scope='sequence_prediction_no_FIMO_pvalue_or_binding_identity'))
    fa.close()
    table = pd.DataFrame(scores)
    etv = table.loc[table.rsid.eq('rs2072596') & table.motif_id.eq('MA0764.4')].iloc[0]
    np.testing.assert_allclose([etv.ref_score,etv.alt_score],[7.977331453,2.2417326946],atol=1e-8)
    table.to_csv(out/'all_resolved_motif_scores.tsv.gz',sep='\t',index=False)
    selected = []
    for rs,g in table.groupby('rsid'):
        top=g.assign(absmod=g.modulation.abs()).sort_values('absmod',ascending=False).head(15)
        binding=g.sort_values('binding_fraction',ascending=False).head(15)
        selected.append(pd.concat([top,binding,g[g.motif_id.eq('MA0764.4')]]).drop_duplicates('motif_id'))
    pd.concat(selected).to_csv(out/'motif_review.tsv',sep='\t',index=False)
    transcripts,features=[],[];digest=hashlib.sha256()
    names={e['target_gene_symbol'] for v in variants for e in v['network_targets']}
    with GTF.open('rb') as handle:
        for raw in handle:
            digest.update(raw)
            if not raw.startswith(b'chr19\t'):continue
            f=raw.decode().rstrip().split('\t')
            if f[2] not in ['transcript','exon','UTR','CDS','start_codon']:continue
            rec=gtf_record(f)
            overlaps=any(rec['start0']<v['end0'] and v['start0']<rec['end0'] for v in variants)
            if f[2]=='transcript':
                if rec['gene_name'] in names or any(v['start0']-1000<=rec['tss0']<v['end0']+1000 for v in variants):transcripts.append(rec)
            elif overlaps:features.append(rec)
    exp={}
    for rep in ['rep1','rep2']:
        p=B/f'foodie_three_cell_20261020/resources_v2/prepared/K562.{rep}.transcripts.tsv'
        d=pd.read_csv(p,sep='\t',keep_default_na=False)
        for row in d.itertuples():
            exp.setdefault(row.transcript_id.split('.')[0],{})[rep]=float(row.TPM if hasattr(row,'TPM') else row.tpm)
    for t in transcripts:t['K562_transcript_TPM']=exp.get(t['transcript_id'].split('.')[0],{})
    for v in variants:
        v['features_in_fragment']=[f for f in features if f['start0']<v['end0'] and v['start0']<f['end0']]
        v['features_at_snp']=[f for f in v['features_in_fragment'] if f['start0']<=v['pos1']-1<f['end0']]
        v['transcript_TSS_in_fragment']=[t for t in transcripts if v['start0']<=t['tss0']<v['end0']]
        v['nearest_target_TSS']=[dict(gene=g,**{k:t[k] for k in ['transcript_id','strand','tss0','K562_transcript_TPM']},distance_to_snp=t['tss0']-(v['pos1']-1))
                                 for g in names for t in sorted([t for t in transcripts if t['gene_name']==g],key=lambda t:abs(t['tss0']-(v['pos1']-1)))[:1]]
    save(out/'fragment_verification.json',dict(variants=variants,annotation_transcripts=transcripts,
         gtf=str(GTF),gtf_sha256=digest.hexdigest(),pfm=str(PFM),pfm_sha256=hashlib.sha256(PFM.read_bytes()).hexdigest(),
         motif_identity_sha256=hashlib.sha256(identity_path.read_bytes()).hexdigest(),
         motif_count=len(pwms),motif_scalar_and_genomic_reconstruction_checks=True,
         ETV4_old_score_reproduced=True,coordinates='BED0 half-open; SNP1; TSS0',
         limitations='Reference hg38/GENCODE v49, not sequenced K562 alleles or experimental TSS. PWM scores are not calibrated P values. Motif identity remains ambiguous.',synthesis_ready=False))
    with (out/'reference_inserts_no_adapters.fasta').open('w') as f:
        for v in variants:
            for allele,seq in [('REF',v['reference_sequence']),('ALT',v['alternate_sequence'])]:
                f.write('>'+v['rsid']+'_'+allele+'_forward_REFERENCE_ONLY\n'+seq+'\n')
    print('VERIFIED',[(v['rsid'],len(v['transcript_TSS_in_fragment']),len(v['features_in_fragment'])) for v in variants],flush=True)


if __name__=='__main__': main()
