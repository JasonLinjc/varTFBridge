#!/usr/bin/env python3
"""Join the four model families without treating unlike assays as independent votes."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

MODELS=['chrombpnet','cherimoya','legnet','malinois']


def main(root):
    frames=[]
    for model in MODELS:
        assert (root/'outputs'/f'{model}.success').exists(),model
        frame=pd.read_csv(root/'outputs'/f'{model}.tsv.gz',sep='\t')
        assert frame.status.eq('ok').all()
        assert frame.edit_id.nunique()==703 and frame.candidate_key.nunique()==702
        assert not frame.duplicated(['edit_id','assay','shift','orientation']).any()
        frames.append(frame)
    scores=pd.concat(frames,ignore_index=True)
    scores.to_csv(root/'outputs/all_model_contexts.tsv.gz',sep='\t',index=False)
    primary=scores.loc[scores['shift'].eq(0)&scores.orientation.eq('forward')].copy()
    assert len(primary)==703*6
    reverse=scores.loc[scores['shift'].eq(0)&scores.orientation.eq('reverse'),['edit_id','model','assay','effect']].rename(columns={'effect':'reverse_effect'})
    primary=primary.merge(reverse,on=['edit_id','model','assay'],validate='one_to_one')
    primary['orientation_sign_agrees']=np.sign(primary.effect)==np.sign(primary.reverse_effect)
    primary['orientation_mean_effect']=(primary.effect+primary.reverse_effect)/2
    shifts=scores.loc[scores.orientation.eq('forward')].groupby(['edit_id','model','assay']).effect.agg(['min','max','count']).reset_index().rename(columns={'min':'position_effect_min','max':'position_effect_max','count':'position_contexts'})
    primary=primary.merge(shifts,on=['edit_id','model','assay'],validate='one_to_one')
    primary['position_sign_stable']=((primary.position_effect_min>0)&(primary.position_effect_max>0))|((primary.position_effect_min<0)&(primary.position_effect_max<0))
    primary['absolute_effect_rank_within_candidate_set']=primary.groupby(['model','assay']).effect.transform(lambda x:x.abs().rank(pct=True))
    primary.to_csv(root/'outputs/primary_edit_scores.tsv.gz',sep='\t',index=False)
    # Keep unresolved edit hypotheses separate; never select the larger prediction.
    primary.loc[primary.interpretation.ne('resolved')].to_csv(root/'outputs/ambiguous_edit_hypotheses.tsv',sep='\t',index=False)
    candidates=pd.read_csv(root/'inputs/candidates.tsv',sep='\t')
    evidence=pd.read_csv(root.parent/'regenie_gtex_genomewide_20260921/metadata/foodie702.tsv',sep='\t')
    table=evidence.merge(candidates[['variant_key','allele_match_status','match_key']],on='variant_key',validate='one_to_one')
    for (model,assay),group in primary.loc[primary.interpretation.eq('resolved')].groupby(['model','assay']):
        cols=['candidate_key','effect','ref_prediction','alt_prediction','reverse_effect','orientation_sign_agrees','position_sign_stable']
        group=group[cols].rename(columns={'candidate_key':'variant_key',**{c:f'{model}_{assay}_{c}' for c in cols[1:]}})
        table=table.merge(group,on='variant_key',how='left',validate='one_to_one')
    assert len(table)==702
    table.to_csv(root/'outputs/foodie702_with_four_models.tsv.gz',sep='\t',index=False)
    coloc=pd.read_csv(root.parent/'regenie_gtex_genomewide_20260921/reports/all/foodie_prior_robust_exact_contexts.tsv',sep='\t')
    selected=primary.loc[primary.candidate_key.isin(coloc.variant_key)]
    selected.to_csv(root/'outputs/five_coloc_candidates_model_scores.tsv',sep='\t',index=False)
    coloc.to_csv(root/'outputs/five_coloc_contexts.tsv',sep='\t',index=False)
    regression=[]
    for model in ['chrombpnet','cherimoya']:
        old=pd.read_csv(root/'inputs'/f'{model}_previous595.csv')
        old=old.loc[old.reference_allele.str.len().eq(1)&old.alternate_allele.str.len().eq(1)].copy()
        old['match_key']=old.chromosome.str.removeprefix('chr')+':'+old.position_1based.astype(str)+':'+old.reference_allele+'>'+old.alternate_allele
        for assay in ['ATAC','DNASE']:
            current=primary.loc[primary.model.eq(model)&primary.assay.eq(assay)&primary.interpretation.eq('resolved')]
            matched=current.merge(old.loc[old.assay.eq(assay),['match_key','alt_vs_ref_log2fc']],on='match_key',validate='one_to_one')
            assert len(matched)>100
            rho=float(matched.effect.corr(matched.alt_vs_ref_log2fc,method='spearman'))
            difference=(matched.effect-matched.alt_vs_ref_log2fc).abs()
            regression.append(dict(model=model,assay=assay,matched_snvs=len(matched),spearman=rho,
                median_absolute_log2fc_difference=float(difference.median()),max_absolute_log2fc_difference=float(difference.max()),
                pass_regression=bool(rho>.98 and difference.median()<.05)))
    (root/'metadata/legacy_regression.json').write_text(json.dumps(regression,indent=2)+'\n')
    assert all(r['pass_regression'] for r in regression),'Earlier-score regression requires investigation'
    summary=dict(status='complete_validated',candidates=702,resolved_candidates=701,ambiguous_candidates=1,
        edit_hypotheses=703,model_families=4,k562_model_assay_outputs=6,primary_edit_scores=len(primary),
        sensitivity_rows=len(scores),coloc_candidates=selected.candidate_key.nunique(),
        models={model:json.loads((root/'metadata'/f'{model}.json').read_text()) for model in MODELS},
        interpretation='Accessibility and reporter scores are separate model predictions, not TF occupancy or gene causality. Candidate-set ranks are not calibrated percentiles or P-values. Shared training data can correlate model predictions.',
        regression=regression)
    (root/'metadata/summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (root/'outputs/success').write_text('All candidates accounted for, all model controls and baseline regression passed.\n')
    print(json.dumps({k:v for k,v in summary.items() if k!='models'},indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    main(p.parse_args().root)
