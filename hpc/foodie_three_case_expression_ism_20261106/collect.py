"""Validate expression ISM, compare backgrounds and contexts, preserve all QC."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

B=Path('/__vartfbridge__/work/varTFBridge')
SOURCE=B/'foodie_three_case_ism_20261106'
OLD=B/'erythroid14_gwfm_missing_local_alphagenome_20260920'
sys.path.insert(0,str(OLD))
import predict_significant_local as old


def read(path):
    return json.loads(path.read_text())


def main(root):
    inputs=root/'inputs';manifest=read(inputs/'manifest.json');tasks=read(inputs/'tasks.json')
    for name,digest in manifest['files'].items():
        assert old.sha(inputs/name)==digest,name
    for name,digest in manifest['historical_sources'].items():
        assert old.sha(name)==digest,name
    out=root/'collected';out.mkdir(exist_ok=False)
    frames=[];controls=[];baseline_rows=[];expected=0;prior_hash_checks=0
    for task in tasks:
        path=root/'predictions'/str(task['task_id'])
        receipt=read(path/'receipt.json');assert receipt['status']=='complete'
        assert receipt['task_definition']==task
        assert receipt['manifest_sha256']==old.sha(inputs/'manifest.json')
        control=receipt['controls']
        assert control['historical_baseline_max_logdiff']<=2e-5
        assert control['reciprocal_swap_max_logdiff']<=2e-5
        assert control['duplicate_baseline_max_logdiff']==0
        assert len(control['identity_edits'])==2 and all(x['max_logdiff']==0 for x in control['identity_edits'])
        controls.append(dict(task_id=task['task_id'],**control))
        mutations=pd.read_csv(path/'mutations.tsv',sep='\t',keep_default_na=False)
        endpoints=pd.read_csv(path/'endpoints.tsv',sep='\t',keep_default_na=False)
        z=np.load(path/'predictions.npz')
        baseline=z['baseline_sum'];mutant=z['mutant_sum']
        assert mutant.shape==(task['expected_mutants'],len(endpoints))
        assert len(mutations)==task['expected_mutants']
        assert not mutations.duplicated(['pos0','to_base']).any()
        assert (mutations.from_base!=mutations.to_base).all()
        good=endpoints.coverage_status.eq('full').to_numpy()
        assert np.array_equal(np.isfinite(baseline),good)
        assert np.isfinite(mutant[:,good]).all() and (mutant[:,good]>=0).all()
        assert np.isnan(mutant[:,~good]).all()
        if task['shift']==0:
            bi=0 if task['background']=='REF' else 1
            prior=pd.read_csv(SOURCE/'ism'/str(task['case_index']*2+bi)/'mutants.tsv',sep='\t')
            joined=mutations.merge(prior[['pos0','to_base','sequence_sha256']],on=['pos0','to_base'],validate='one_to_one',suffixes=('','_prior'))
            assert len(joined)==len(mutations) and joined.sequence_sha256.eq(joined.sequence_sha256_prior).all()
            prior_hash_checks+=len(joined)
        delta=np.log2(1+mutant)-np.log2(1+baseline)
        for j,e in enumerate(endpoints.to_dict('records')):
            baseline_rows.append(dict(**e,background=task['background'],shift=task['shift'],baseline_sum=baseline[j]))
            frame=mutations.copy()
            for key,value in e.items():
                if key=='rsid':
                    assert frame.rsid.eq(value).all()
                else:
                    frame[key]=value
            frame['baseline_sum']=baseline[j];frame['mutant_sum']=mutant[:,j];frame['effect']=delta[:,j]
            frames.append(frame)
        expected+=len(mutations)
    assert expected==manifest['expected_mutant_contexts']==1692
    assert prior_hash_checks==564
    long=pd.concat(frames,ignore_index=True)
    identity=['rsid','pos0','to_base','background','shift','endpoint_id','scorer','track_index']
    assert not long.duplicated(identity).any()
    long.to_csv(out/'all_mutation_endpoint_effects.tsv.gz',sep='\t',index=False)
    pd.DataFrame(baseline_rows).to_csv(out/'baseline_endpoints.tsv',sep='\t',index=False)
    groups=['rsid','background','shift','endpoint_id','scorer','track_index','gene','track_strand','group']
    grouped=(long.assign(abs_effect=long.effect.abs()).groupby(groups,dropna=False)
             .agg(mean_signed_effect=('effect','mean'),mean_abs_effect=('abs_effect','mean'),
                  measured_edits=('effect','count'),intended_edits=('effect','size'),
                  positions=('pos0','nunique')).reset_index())
    grouped.to_csv(out/'motif_flank_by_context.tsv',sep='\t',index=False)
    motif_members=long[long.group.eq('motif_span')].copy()
    motif_members['motif_component']=motif_members.motif_TFs.str.split(';')
    motif_members=motif_members.explode('motif_component')
    motif_groups=[g for g in groups if g!='group']+['motif_component']
    motif_specific=(motif_members.assign(abs_effect=motif_members.effect.abs()).groupby(motif_groups,dropna=False)
        .agg(mean_signed_effect=('effect','mean'),mean_abs_effect=('abs_effect','mean'),
             measured_edits=('effect','count'),positions=('pos0','nunique')).reset_index())
    motif_specific.to_csv(out/'motif_specific_expression_by_context.tsv',sep='\t',index=False)
    context_keys=['rsid','pos0','from_base','to_base','background','endpoint_id','scorer','track_index','gene','track_strand','group','motif_TFs']
    context=(long.groupby(context_keys,dropna=False)
             .agg(effect_mean=('effect','mean'),effect_min=('effect','min'),effect_max=('effect','max'),
                  measured_contexts=('effect','count'),intended_contexts=('effect','size')).reset_index())
    assert context.intended_contexts.eq(3).all()
    context['stable_direction']=(context.measured_contexts.eq(3)&((context.effect_min>1e-5)|(context.effect_max< -1e-5)))
    context.to_csv(out/'mutation_context_robustness.tsv.gz',sep='\t',index=False)
    pairkeys=['rsid','pos0','from_base','to_base','shift','endpoint_id','scorer','track_index']
    ref=long[long.background.eq('REF')]
    alt=long[long.background.eq('ALT')]
    paired=ref.merge(alt[pairkeys+['effect','baseline_sum','mutant_sum']],on=pairkeys,validate='one_to_one',suffixes=('_REF','_ALT'))
    assert len(paired)*2==len(long)
    paired['original_allelic_effect']=np.log2(1+paired.baseline_sum_ALT)-np.log2(1+paired.baseline_sum_REF)
    paired['edited_allelic_effect']=np.log2(1+paired.mutant_sum_ALT)-np.log2(1+paired.mutant_sum_REF)
    paired['conditional_interaction']=paired.effect_ALT-paired.effect_REF
    error=(paired.edited_allelic_effect-paired.original_allelic_effect-paired.conditional_interaction).dropna().abs()
    assert len(error) and error.max()<1e-10
    paired['absolute_contrast_attenuation']=paired.original_allelic_effect.abs()-paired.edited_allelic_effect.abs()
    paired['allelic_direction_reversal']=paired.original_allelic_effect*paired.edited_allelic_effect<0
    paired.to_csv(out/'paired_background_interactions.tsv.gz',sep='\t',index=False)
    pair_groups=['rsid','endpoint_id','scorer','track_index','gene','track_strand','group','shift']
    interaction_summary=(paired.groupby(pair_groups,dropna=False)
        .agg(mean_interaction=('conditional_interaction','mean'),
             mean_absolute_attenuation=('absolute_contrast_attenuation','mean'),
             original_allelic_effect=('original_allelic_effect','first'),
             edited_allelic_effect_mean=('edited_allelic_effect','mean'),
             measured_edits=('conditional_interaction','count'),intended_edits=('conditional_interaction','size')).reset_index())
    interaction_summary.to_csv(out/'interaction_summary_by_context.tsv',sep='\t',index=False)
    robust_keys=[k for k in pair_groups if k!='shift']
    robust=(interaction_summary.groupby(robust_keys,dropna=False)
        .agg(attenuation_min=('mean_absolute_attenuation','min'),attenuation_max=('mean_absolute_attenuation','max'),
             attenuation_mean=('mean_absolute_attenuation','mean'),
             measured_contexts=('mean_absolute_attenuation','count'),intended_contexts=('mean_absolute_attenuation','size')).reset_index())
    assert robust.intended_contexts.eq(3).all()
    robust['stable_mean_attenuation']=robust.measured_contexts.eq(3)&robust.attenuation_min.gt(1e-5)
    robust['stable_mean_amplification']=robust.measured_contexts.eq(3)&robust.attenuation_max.lt(-1e-5)
    robust.to_csv(out/'allelic_contrast_context_summary.tsv',sep='\t',index=False)
    # Match substitution class descriptively, without implying a calibrated null.
    strata=(long.groupby(groups+['from_base','to_base'],dropna=False)
            .agg(mean_abs_effect=('effect',lambda x:x.abs().mean()),measured_edits=('effect','count')).reset_index())
    sk=[g for g in groups if g!='group']+['from_base','to_base']
    core=strata[strata.group.eq('motif_span')]
    flank=strata[strata.group.eq('flank')]
    shared=core.merge(flank,on=sk,validate='one_to_one',suffixes=('_motif','_flank'))
    shared['motif_minus_flank_abs']=shared.mean_abs_effect_motif-shared.mean_abs_effect_flank
    shared.to_csv(out/'shared_substitution_class_comparison.tsv',sep='\t',index=False)
    # Reuse the earlier complete promoter annotation and RNA view only to select
    # human-readable rows; full tables above retain every target and TSS.
    prior=SOURCE/'review_v2_20261106'
    cage=pd.read_csv(prior/'CAGE_promoters_prespecified_views.tsv',sep='\t')
    rna=pd.read_csv(prior/'all_competing_gene_RNA.tsv',sep='\t')
    views=pd.concat([cage,rna],ignore_index=True)
    keys=['rsid','endpoint_id','scorer','track_index']
    assert not views.duplicated(keys).any()
    for filename,data in [('focused_motif_flank.tsv',grouped),('focused_interactions.tsv',interaction_summary)]:
        small=data.merge(views[keys+['has_MANE','highest_measured_TPM_TSS','nearest_TSS','tpm_partial_mean']],on=keys,how='inner',validate='many_to_one')
        small.to_csv(out/filename,sep='\t',index=False)
    # Original evidence fields are retained verbatim; new fields describe only
    # the additional computational coverage, not a revised causal tier.
    source=B/'foodie210_gpn_alphagenome_20261106/release/all210_preserved_evidence_overlay.tsv'
    evidence=pd.read_csv(source,sep='\t',dtype=str,keep_default_na=False)
    original=evidence[evidence.rsid.isin(long.rsid.unique())].copy()
    overlay=original.copy()
    overlay['expression_ISM_run']=root.name
    overlay['expression_ISM_compute_QC']='passed'
    overlay['expression_ISM_contexts']='forward shifts -128,0,+128; one checkpoint'
    overlay['expression_ISM_genetic_QC_override']='False'
    overlay.to_csv(out/'three_cases_preserved_evidence_overlay.tsv',sep='\t',index=False)
    reloaded=pd.read_csv(out/'three_cases_preserved_evidence_overlay.tsv',sep='\t',dtype=str,keep_default_na=False)
    assert reloaded[original.columns].equals(original.reset_index(drop=True))
    for path,digest in manifest['historical_sources'].items():
        assert old.sha(path)==digest,path
    validation=dict(status='complete',tasks=len(tasks),mutant_contexts=expected,
                    center_mutant_sequence_hashes_matching_previous_ISM=prior_hash_checks,
                    endpoint_rows=len(long),measured_endpoint_rows=int(long.effect.notna().sum()),
                    missing_endpoint_rows=int(long.effect.isna().sum()),
                    paired_rows=len(paired),interaction_identity_max_error=float(error.max()),
                    preserved_original_columns=len(original.columns),preserved_case_rows=len(original),
                    historical_sources_unchanged=True,controls=controls,
                    output_hashes={p.name:old.sha(p) for p in out.iterdir() if p.is_file()},
                    limits=['same-model descriptive support, not TF mediation proof',
                            'motif spans are not PWM-information-defined core columns',
                            'flank comparisons are not calibrated enrichment tests',
                            'no RC or multiple checkpoints; missing full windows remain NA'])
    (out/'VALIDATION.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps({k:v for k,v in validation.items() if k not in ['controls','output_hashes','limits']}))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True)
    main(p.parse_args().root)
