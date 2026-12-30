"""Read-only interpretation adapter for completed ISM and expression outputs.

Write a new review directory; never change prediction, genetic QC or tier files.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(root, out):
    validation = json.loads((root/'collected/VALIDATION.json').read_text())
    assert validation['status']=='complete'
    out.mkdir(parents=True,exist_ok=False)
    source = root/'collected'
    inputs = root/'inputs'
    cases = json.loads((inputs/'cases.json').read_text())
    tracks = json.loads((inputs/'chrom_tracks.json').read_text())
    summary = pd.read_csv(source/'ism_track_summary.tsv',sep='\t')
    summary['motif_core_to_flank_abs_ratio'] = summary.motif_core_mean_abs / summary.flank_mean_abs.replace(0,np.nan)
    summary['footprint_to_flank_abs_ratio'] = summary.footprint_mean_abs / summary.flank_mean_abs.replace(0,np.nan)
    baseline_rows=[]
    for ci,case in enumerate(cases):
        r=np.load(root/'ism'/str(ci*2)/'predictions.npz')['baseline_sum']
        a=np.load(root/'ism'/str(ci*2+1)/'predictions.npz')['baseline_sum']
        effects=np.log2(1+a)-np.log2(1+r)
        for ti,t in enumerate(tracks):
            baseline_rows.append(dict(rsid=case['rsid'],scorer=t['scorer'],track_index=t['track_index'],
                                      original_variant_effect=float(effects[ti])))
    summary=summary.merge(pd.DataFrame(baseline_rows),on=['rsid','scorer','track_index'],validate='many_to_one')
    summary.to_csv(out/'motif_localization.tsv',sep='\t',index=False)

    # Existing TPM is used solely to annotate promoters, never to choose a TSS
    # based on its predicted allele effect. Version differences remain visible.
    oldtx=pd.read_csv(inputs/'transcripts.tsv',sep='\t')
    oldtx['stable_id']=oldtx.stable_transcript_id.fillna(oldtx.transcript_id.str.split('.').str[0])
    assert oldtx.stable_id.notna().all()
    assert not oldtx.stable_id.duplicated().any()
    current=pd.read_csv(inputs/'gencode49_transcripts.tsv',sep='\t')
    current['stable_id']=current.transcript_id.str.split('.').str[0]
    assert not current.stable_id.duplicated().any()
    current=current.merge(oldtx[['stable_id','transcript_id','tss0','rep1_TPM','rep2_TPM','expression_status','version_match']],
                          on='stable_id',how='left',validate='one_to_one',suffixes=('','_previous'))
    current['same_TSS_as_previous']=current.tss0.eq(current.tss0_previous)
    current['same_version_as_previous']=current.transcript_id.eq(current.transcript_id_previous)
    current.to_csv(out/'transcript_annotation_bridge.tsv',sep='\t',index=False)
    expr=pd.read_csv(source/'expression_endpoint_summary.tsv',sep='\t')
    promoter_rows=[]
    for row in expr[expr.scorer.eq('CAGE')].to_dict('records'):
        tx=current[current.gene_name.eq(row['gene']) & current.tss0.eq(row['tss0'])]
        assert len(tx)
        # Some historical rows contain quantified stable transcript IDs but no
        # old annotation/TSS (not duplicate transcripts). Bridge to current
        # GENCODE explicitly; retain that missing-old-TSS qualification.
        measured=tx.expression_status.eq('measured') & (tx.same_TSS_as_previous | tx.tss0_previous.isna())
        tpm1=pd.to_numeric(tx.loc[measured,'rep1_TPM'],errors='coerce')
        tpm2=pd.to_numeric(tx.loc[measured,'rep2_TPM'],errors='coerce')
        row.update(n_current_transcripts=len(tx),n_mapped_measured_transcripts=int(measured.sum()),
                   tpm_rep1_partial_sum=float(tpm1.sum(min_count=1)),
                   tpm_rep2_partial_sum=float(tpm2.sum(min_count=1)),
                   expression_annotation_complete=bool(measured.all()),
                   n_TPM_bridged_without_previous_TSS=int((measured & tx.tss0_previous.isna()).sum()),
                   has_MANE=bool(tx.tags.fillna('').str.contains('MANE_Select').any()),
                   transcript_version_differences=int((measured & ~tx.same_version_as_previous).sum()),
                   distance_to_variant=int(row['tss0'])-next(c['pos']-1 for c in cases if c['rsid']==row['rsid']))
        promoter_rows.append(row)
    promoters=pd.DataFrame(promoter_rows)
    promoters['tpm_partial_mean']=(promoters.tpm_rep1_partial_sum+promoters.tpm_rep2_partial_sum)/2
    promoters['highest_measured_TPM_TSS']=False
    promoters['nearest_TSS']=False
    for _,g in promoters.groupby(['rsid','gene']):
        # Ties are retained. "Highest" is relative to measured transcripts only.
        if g.tpm_partial_mean.notna().any():
            promoters.loc[g.index,'highest_measured_TPM_TSS']=g.tpm_partial_mean.eq(g.tpm_partial_mean.max())
        promoters.loc[g.index,'nearest_TSS']=g.distance_to_variant.abs().eq(g.distance_to_variant.abs().min())
    promoters.to_csv(out/'all_CAGE_promoters.tsv',sep='\t',index=False)
    promoters[promoters.has_MANE|promoters.highest_measured_TPM_TSS|promoters.nearest_TSS].to_csv(
        out/'CAGE_promoters_prespecified_views.tsv',sep='\t',index=False)
    expr[expr.scorer.eq('RNA_SEQ')].to_csv(out/'all_competing_gene_RNA.tsv',sep='\t',index=False)

    # Same-model motif localization is descriptive, not calibrated enrichment.
    mut=pd.read_csv(source/'ism_matched_track_mutations.tsv.gz',sep='\t')
    positions=(mut[~mut.focal_base].assign(abs_effect=lambda x:x.effect.abs())
               .groupby(['rsid','background','scorer','track_index','name','pos0','in_footprint','motif_core'],dropna=False)
               .agg(mean_abs_effect=('abs_effect','mean'),mean_signed_effect=('effect','mean'),n_substitutions=('effect','size'))
               .reset_index())
    assert positions.n_substitutions.eq(3).all()
    positions.sort_values('mean_abs_effect',ascending=False).groupby(
        ['rsid','background','scorer','track_index'],sort=False).head(5).to_csv(out/'top5_sensitive_positions.tsv',sep='\t',index=False)
    for frame in [summary,promoters,expr]:
        assert set(frame.rsid)=={c['rsid'] for c in cases}
    sources=[source/'VALIDATION.json',source/'ism_track_summary.tsv',source/'expression_endpoint_summary.tsv',
             source/'ism_matched_track_mutations.tsv.gz',inputs/'transcripts.tsv',inputs/'gencode49_transcripts.tsv']
    (out/'REVIEW_VALIDATION.json').write_text(json.dumps(dict(status='complete',
        mutations=validation['completed_mutants'],motif_summary_rows=len(summary),
        CAGE_promoter_rows=len(promoters),RNA_endpoint_rows=int(expr.scorer.eq('RNA_SEQ').sum()),
        genetic_QC_modified=False,interpretation='Descriptive AlphaGenome model support; no new statistical significance or causal proof',
        sources={str(p):sha(p) for p in sources}),indent=2)+'\n')
    print(json.dumps(dict(motif_summary_rows=len(summary),CAGE_promoters=len(promoters),RNA_rows=int(expr.scorer.eq('RNA_SEQ').sum()))))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--root',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    args=p.parse_args()
    main(args.root,args.out)
