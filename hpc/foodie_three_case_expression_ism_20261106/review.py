"""Review completed expression ISM without editing original predictions or QC."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(root, out):
    source=root/'collected'
    validation=json.loads((source/'VALIDATION.json').read_text())
    assert validation['status']=='complete' and validation['tasks']==18
    for name,digest in validation['output_hashes'].items():
        assert sha(source/name)==digest,name
    inputs=json.loads((root/'inputs/manifest.json').read_text())
    for name,digest in inputs['historical_sources'].items():
        assert sha(Path(name))==digest,name
    out.mkdir(exist_ok=False)
    focus=pd.read_csv(source/'focused_interactions.tsv',sep='\t')
    focus['attenuation_fraction']=focus.mean_absolute_attenuation/focus.original_allelic_effect.abs().replace(0,np.nan)
    keys=['rsid','gene','endpoint_id','scorer','track_index','track_strand','group']
    summary=focus.groupby(keys,dropna=False).agg(
        baseline_min=('original_allelic_effect','min'),baseline_max=('original_allelic_effect','max'),
        attenuation_min=('mean_absolute_attenuation','min'),attenuation_max=('mean_absolute_attenuation','max'),
        attenuation_mean=('mean_absolute_attenuation','mean'),
        fraction_min=('attenuation_fraction','min'),fraction_max=('attenuation_fraction','max'),
        contexts=('mean_absolute_attenuation','count'),intended_contexts=('mean_absolute_attenuation','size'),
        edits_per_context=('intended_edits','first'),has_MANE=('has_MANE','first'),
        nearest_TSS=('nearest_TSS','first'),highest_measured_TPM_TSS=('highest_measured_TPM_TSS','first'),
        tpm_partial_mean=('tpm_partial_mean','first')).reset_index()
    assert summary.intended_contexts.eq(3).all()
    summary['mean_attenuation_positive_all_contexts']=summary.contexts.eq(3)&summary.attenuation_min.gt(1e-5)
    summary['original_effect_sign_stable']=summary.contexts.eq(3)&((summary.baseline_min>1e-5)|(summary.baseline_max< -1e-5))
    summary['numerical_direction_tolerance']=1e-5
    summary['fraction_is_expression_reduction']=False
    summary.to_csv(out/'endpoint_context_summary.tsv',sep='\t',index=False)
    primary=summary[(summary.scorer.eq('RNA_SEQ')&summary.track_strand.ne('.'))|
                    (summary.scorer.eq('CAGE')&(summary.has_MANE.eq(True)|((summary.gene=='HK1')&summary.nearest_TSS.eq(True))))]
    primary.to_csv(out/'primary_readouts.tsv',sep='\t',index=False)

    paired=pd.read_csv(source/'paired_background_interactions.tsv.gz',sep='\t')
    assert len(paired)==validation['paired_rows']
    # Verify arithmetic from raw sums, rather than relying only on summary labels.
    d0=np.log2(1+paired.baseline_sum_ALT)-np.log2(1+paired.baseline_sum_REF)
    dm=np.log2(1+paired.mutant_sum_ALT)-np.log2(1+paired.mutant_sum_REF)
    assert np.allclose(d0,paired.original_allelic_effect,equal_nan=True,rtol=0,atol=1e-12)
    attenuation=d0.abs()-dm.abs()
    assert np.allclose(attenuation,paired.absolute_contrast_attenuation,equal_nan=True,rtol=0,atol=1e-12)
    editkeys=['rsid','gene','endpoint_id','scorer','track_index','track_strand','group','pos0','from_base','to_base']
    edits=paired.groupby(editkeys,dropna=False).agg(
        attenuation_min=('absolute_contrast_attenuation','min'),attenuation_max=('absolute_contrast_attenuation','max'),
        contexts=('absolute_contrast_attenuation','count'),intended_contexts=('absolute_contrast_attenuation','size'),
        original_min=('original_allelic_effect','min'),original_max=('original_allelic_effect','max'),
        reversals=('allelic_direction_reversal','sum')).reset_index()
    assert edits.intended_contexts.eq(3).all()
    edits['stable_attenuator']=edits.contexts.eq(3)&edits.attenuation_min.gt(1e-5)
    edits['stable_amplifier']=edits.contexts.eq(3)&edits.attenuation_max.lt(-1e-5)
    edits['fully_measured']=edits.contexts.eq(3)
    edits.to_csv(out/'per_edit_attenuation_contexts.tsv.gz',sep='\t',index=False)
    stability=edits.groupby(keys,dropna=False).agg(
        intended_edits=('stable_attenuator','size'),measured_edits=('fully_measured','sum'),
        stable_attenuators=('stable_attenuator','sum'),stable_amplifiers=('stable_amplifier','sum')).reset_index()
    stability['stable_attenuator_fraction']=stability.stable_attenuators/stability.measured_edits.replace(0,np.nan)
    stability.to_csv(out/'per_edit_stability_counts.tsv',sep='\t',index=False)
    primary.merge(stability,on=keys,validate='one_to_one').to_csv(out/'primary_readouts_with_edit_stability.tsv',sep='\t',index=False)

    # Shared substitution classes check whether motif/flank differences persist
    # after equal weighting of available REF->base classes; descriptive only.
    shared=pd.read_csv(source/'shared_substitution_class_comparison.tsv',sep='\t')
    sk=[x for x in keys if x!='group']+['background','shift']
    stratified=shared.groupby(sk,dropna=False).agg(
        difference=('motif_minus_flank_abs','mean'),measured_classes=('motif_minus_flank_abs','count'),
        intended_classes=('motif_minus_flank_abs','size')).reset_index()
    stratified.to_csv(out/'substitution_class_sensitivity.tsv',sep='\t',index=False)
    observed_source=Path(next(p for p in inputs['historical_sources'] if p.endswith('all210_preserved_evidence_overlay.tsv')))
    original=pd.read_csv(observed_source,sep='\t',dtype=str,keep_default_na=False)
    overlay=pd.read_csv(source/'three_cases_preserved_evidence_overlay.tsv',sep='\t',dtype=str,keep_default_na=False)
    subset=original[original.variant_key.isin(overlay.variant_key)].set_index('variant_key')
    assert overlay.set_index('variant_key')[subset.columns].equals(subset.loc[overlay.variant_key])
    qc=dict(status='passed',tasks=18,mutant_contexts=1692,raw_paired_rows=len(paired),
            historical_hashes_unchanged=True,original_columns_preserved=len(original.columns),
            input_validation_sha256=sha(source/'VALIDATION.json'),
            per_edit_context_count_verified=True,score_arithmetic_independently_recalculated=True,
            no_new_model_inference=True,no_QC_override=True,
            limits='Three forward shifts of one checkpoint, local descriptive controls; no biological mediation or unique TF/gene proof',
            output_hashes={p.name:sha(p) for p in out.iterdir() if p.is_file()})
    (out/'REVIEW_VALIDATION.json').write_text(json.dumps(qc,indent=2)+'\n')
    print(json.dumps({k:v for k,v in qc.items() if k!='output_hashes'}))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();main(a.root,a.out)
