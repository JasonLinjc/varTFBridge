"""Collect fresh AlphaGenome alongside independent GPN evidence; preserve QC."""
import json
from pathlib import Path
import re
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from integrate import B,ROOT,sha,save_json,pct

R=ROOT
out=R/'final';out.mkdir(exist_ok=False)
base=pd.read_csv(B/'foodie210_evidence_tiers_20261106/small/all210_preserved_evidence_tiers.tsv',sep='\t',dtype=str,keep_default_na=False)
gpn=pd.read_csv(R/'small/all210_GPN_overlay.tsv',sep='\t',dtype=str,keep_default_na=False)
tracks=json.loads((B/'erythroid14_gwfm_missing_local_alphagenome_20260920/tracks.json').read_text())
meta=[];long=[];sums=[]
for shard in range(4):
    d=R/'fresh_predictions'/str(shard)
    rec=json.loads((d/'receipt.json').read_text());assert rec['status']=='complete';meta.append(rec)
    for row in pd.read_csv(d/'completed.tsv',sep='\t').to_dict('records'):
        assert sha(row['path'])==row['sha256']
        z=np.load(row['path']);assert str(z['variant_key'])==row['variant_key']
        scores=z['scores'];assert scores.shape==(row['contexts'],len(tracks))
        assert np.isfinite(scores).all()
        err=float(np.max(np.abs(np.log2(1+z['alt_sum'])-np.log2(1+z['ref_sum'])-scores)));assert err<2e-5
        center=np.flatnonzero((z['shifts']==0)&(~z['reverse']))[0]
        r=base[base.variant_key.eq(row['variant_key'])].iloc[0]
        tfs=set(r.current_all_motif_TF_competitors.split(';'))-{''}
        record=dict(variant_key=row['variant_key'],AG_primary_status='complete_K562_REF_ALT',AG_contexts=row['contexts'],AG_checkpoint_sha256=rec['checkpoint_sha256'],AG_primary_route=rec['route'],AG_context_bp=rec['context_bp'],AG_sign_threshold=1e-5,AG_indel_window_caveat='anchor_window_not_homologous_base_alignment' if r.is_SNV!='True' else 'not_applicable_SNV')
        for i,t in enumerate(tracks):
            vals=scores[:,i];positive=bool(np.all(vals>1e-5));negative=bool(np.all(vals< -1e-5))
            direction='gain' if positive else 'loss' if negative else 'near_zero_or_context_variable'
            tf_match=[]
            if t['scorer']=='CHIP_TF':
                target=t['name'].split('TF ChIP-seq ',1)[-1].split(' ',1)[0]
                tf_match=[target] if target in tfs else []
            long.append(dict(variant_key=row['variant_key'],rsid=row['rsid'],scorer=t['scorer'],track_index=t['track_index'],track_name=t['name'],motif_TF_match=';'.join(tf_match),primary_effect=float(vals[center]),min_effect=float(vals.min()),max_effect=float(vals.max()),context_direction=direction,n_contexts=len(vals),REF_sum=float(z['ref_sum'][center,i]),ALT_sum=float(z['alt_sum'][center,i]),source=row['path']))
            if t['scorer'] in ['ATAC','DNASE']:
                assay=t['scorer'];record.update({f'AG_{assay}_primary':float(vals[center]),f'AG_{assay}_min':float(vals.min()),f'AG_{assay}_max':float(vals.max()),f'AG_{assay}_direction':direction})
        a,b=record['AG_ATAC_direction'],record['AG_DNASE_direction']
        record['AG_accessibility_interpretation']='both_context_stable_'+a if a==b and a in ['gain','loss'] else 'assay_or_context_disagreement_or_near_zero'
        sums.append(record)
summary=pd.DataFrame(sums);assert len(summary)==210 and summary.variant_key.is_unique
long=pd.DataFrame(long);assert len(long)==210*318
summary=summary.merge(long[long.motif_TF_match.ne('')].groupby('variant_key').agg(AG_motif_matched_TFs=('motif_TF_match',lambda x:';'.join(sorted(set(x)))),AG_motif_matched_track_n=('track_name','size')).reset_index(),on='variant_key',how='left',validate='one_to_one')
final=gpn.merge(summary,on='variant_key',validate='one_to_one')
assert final[base.columns].equals(base)
final['AG_primary_not_a_QC_override']=True
final.to_csv(out/'all210_preserved_GPN_AlphaGenome.tsv',sep='\t',index=False)
long.to_csv(out/'all210_AlphaGenome_track_context_summary.tsv.gz',sep='\t',index=False)
long[long.motif_TF_match.ne('')].to_csv(out/'motif_matched_AlphaGenome_TF_tracks.tsv',sep='\t',index=False)
reps=pd.read_csv(B/'foodie210_evidence_tiers_20261106/small/representative_cases.tsv',sep='\t')
final[final.rsid.isin(reps.rsid)].to_csv(out/'five_cases.tsv',sep='\t',index=False)
long[long.rsid.isin(reps.rsid)&((long.motif_TF_match.ne(''))|long.scorer.isin(['ATAC','DNASE']))].to_csv(out/'five_cases_AlphaGenome_tracks.tsv',sep='\t',index=False)
# Frozen tiers are not recalculated. Show incremental observations, no trained model or causal score.
rows=[]
for tier,d in final.groupby('current_tier'):
    for ag,g in d.groupby('AG_accessibility_interpretation'):
        rows.append(dict(frozen_tier=tier,AG_accessibility=ag,n=len(g),GPN_P_measured=int(g.gpn_P_status.eq('matched').sum()),GPN_M_measured=int(g.gpn_M_status.eq('matched').sum()),GPN_V_measured=int(g.gpn_V_status.eq('matched').sum())))
pd.DataFrame(rows).to_csv(out/'frozen_tier_incremental_evidence.tsv',sep='\t',index=False)
# Descriptive association only, neither independence from LD nor validation.
corr=[]
for m in ['P','M','V']:
    for a in ['ATAC','DNASE']:
        x=pd.to_numeric(final[f'gpn_{m}_abs_llr_calibrated'],errors='coerce');y=final[f'AG_{a}_primary'].abs();mask=x.notna()&y.notna()
        rho=float(spearmanr(x[mask],y[mask]).statistic)
        corr.append(dict(GPN_model=m,AG_endpoint=a,n=int(mask.sum()),spearman_rho=rho,inference='descriptive_only_no_pvalue_LD_and_selection_not_calibrated'))
pd.DataFrame(corr).to_csv(out/'GPN_AlphaGenome_descriptive_correlations.tsv',sep='\t',index=False)
# Compare fresh central scores with cached exact-key allele predictions, keep differences.
cached=pd.read_csv(R/'evidence/AlphaGenome_all_CS_and_candidates.tsv.gz',sep='\t')
cmp=summary.merge(cached[['variant_key','AG_ATAC','AG_DNASE']],on='variant_key',validate='one_to_one')
for a in ['ATAC','DNASE']:cmp['difference_'+a]=cmp['AG_'+a+'_primary']-cmp['AG_'+a]
cmp.to_csv(out/'fresh_vs_cached_AlphaGenome.tsv',sep='\t',index=False)
validation=dict(variants=210,track_rows=len(long),contexts=sum(x['contexts'] for x in meta),original_columns_preserved=True,original_tiers_and_QC_unchanged=True,missing_PIP_not_imputed=True,gpn_models_separate=True,AG_context_counts=summary.AG_contexts.value_counts().to_dict(),AG_accessibility=summary.AG_accessibility_interpretation.value_counts().to_dict(),matched_TF_variants=int(summary.AG_motif_matched_track_n.notna().sum()),fresh_vs_cached_variants=len(cmp),maximum_cached_accessibility_difference=float(cmp[['difference_ATAC','difference_DNASE']].abs().max().max()),source_job_ids=[x['job_id'] for x in meta])
save_json(out/'VALIDATION.json',validation)
save_json(out/'OUTPUT_SHA256.json',{p.name:sha(p) for p in out.iterdir() if p.is_file()})
print(json.dumps(validation,indent=2))
