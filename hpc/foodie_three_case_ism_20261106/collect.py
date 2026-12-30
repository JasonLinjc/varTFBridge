"""Collect only complete jobs; keep descriptive ISM separate from genetic QC."""
import argparse
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd


def read(path):
    return json.loads(path.read_text())


def main(root):
    inputs = root/'inputs'
    cases = read(inputs/'cases.json')
    tracks = read(inputs/'chrom_tracks.json')
    motif = pd.read_csv(inputs/'motifs.tsv', sep='\t')
    out = root/'collected'
    out.mkdir(exist_ok=False)
    summaries, long_rows, interactions = [], [], []
    controls = []
    completed_mutants = 0
    for ci, case in enumerate(cases):
        buffers = {}
        components = set(case['usable_TFs'].replace('::',';').split(';'))
        selected = [i for i,t in enumerate(tracks) if t['scorer']!='CHIP_TF'
                    or re.search(r'TF ChIP-seq (\S+)',t['name'])[1] in components]
        for bi, bg in enumerate(['REF','ALT']):
            path = root/'ism'/str(ci*2+bi)
            receipt = read(path/'receipt.json')
            assert receipt['status']=='complete'
            rows = pd.read_csv(path/'mutants.tsv',sep='\t')
            z = np.load(path/'predictions.npz')
            baseline, mutant = z['baseline_sum'], z['mutant_sum']
            assert len(rows)==case['expected_mutants_per_background']==mutant.shape[0]
            assert mutant.shape[1]==baseline.shape[0]==len(tracks)
            assert not rows.duplicated(['pos0','to_base']).any()
            assert np.isfinite(mutant).all() and (mutant>=0).all()
            delta = np.log2(1+mutant)-np.log2(1+baseline)
            smoke = np.load(root/'smoke/0'/(case['rsid']+'.npz'))
            baseline_logdiff = float(np.max(np.abs(np.log2(1+baseline)-np.log2(1+smoke['ref_sum' if bg=='REF' else 'alt_sum']))))
            assert baseline_logdiff<2e-5
            controls.append(dict(rsid=case['rsid'],background=bg,baseline_max_logdiff=baseline_logdiff))
            buffers[bg] = (rows,baseline,mutant,delta)
            completed_mutants += len(rows)
            for i in selected:
                track = tracks[i]
                tf = re.search(r'TF ChIP-seq (\S+)',track['name'])[1] if track['scorer']=='CHIP_TF' else ''
                hits = motif[motif.rsid.eq(case['rsid']) & motif.TF.fillna('').map(lambda x:tf in x.split('::'))] if tf else motif.iloc[:0]
                hits = hits[hits.complete_in_fp.astype(str).str.lower().eq('true')]
                core = rows.pos0.map(lambda p:any(int(h.start0)<=p<int(h.end0) for h in hits.itertuples()))
                # Exclude the focal SNP from REF-vs-ALT interaction summaries.
                eligible = ~rows.focal_base
                fp_mask = rows.in_footprint & eligible
                flank = ~rows.in_footprint & eligible
                cm = core & eligible
                values = np.abs(delta[:,i])
                summaries.append(dict(rsid=case['rsid'],background=bg,**track,TF=tf,
                                      baseline_sum=float(baseline[i]),
                                      footprint_mean_abs=float(values[fp_mask].mean()),
                                      flank_mean_abs=float(values[flank].mean()),
                                      motif_core_mean_abs=float(values[cm].mean()) if cm.any() else np.nan,
                                      motif_core_bases=int(rows.loc[cm,'pos0'].nunique()),
                                      descriptive_only=True))
                part = rows.copy()
                for key,val in track.items():
                    part[key]=val
                part['baseline_sum']=baseline[i]
                part['mutant_sum']=mutant[:,i]
                part['effect']=delta[:,i]
                part['motif_core']=core
                long_rows.append(part)
        # The focal REF->ALT mutation must reproduce the opposite baseline;
        # this also catches wrong genomic offsets and incorrect backgrounds.
        for bg, opposite in [('REF','ALT'),('ALT','REF')]:
            rows,baseline,mutant,delta=buffers[bg]
            target = case['alt'] if bg=='REF' else case['ref']
            mask=rows.focal_base & rows.to_base.eq(target)
            assert mask.sum()==1
            deviation=float(np.max(np.abs(np.log2(1+mutant[mask][0])-np.log2(1+buffers[opposite][1]))))
            assert deviation<2e-5
            controls.append(dict(rsid=case['rsid'],background=bg,focal_swap_max_logdiff=deviation))
        r,_,_,rd = buffers['REF']
        a,_,_,ad = buffers['ALT']
        ri=r[~r.focal_base].index
        ai=a[~a.focal_base].index
        assert list(zip(r.loc[ri,'pos0'],r.loc[ri,'to_base']))==list(zip(a.loc[ai,'pos0'],a.loc[ai,'to_base']))
        for i in selected:
            interaction=ad[ai,i]-rd[ri,i]
            interactions.append(dict(rsid=case['rsid'],**tracks[i],
                                     conditional_difference_mean_abs=float(np.abs(interaction).mean()),
                                     conditional_difference_max_abs=float(np.abs(interaction).max()),
                                     focal_base_excluded=True,descriptive_only=True))
    assert completed_mutants==read(inputs/'manifest.json')['expected_mutants']==786
    pd.DataFrame(summaries).to_csv(out/'ism_track_summary.tsv',sep='\t',index=False)
    pd.concat(long_rows,ignore_index=True).to_csv(out/'ism_matched_track_mutations.tsv.gz',sep='\t',index=False)
    pd.DataFrame(interactions).to_csv(out/'ism_conditional_differences.tsv',sep='\t',index=False)
    effects=[]
    for ci,case in enumerate(cases):
        path=root/'expression'/str(ci)
        assert read(path/'receipt.json')['status']=='complete'
        df=pd.read_csv(path/'expression.tsv.gz',sep='\t')
        keys=['rsid','endpoint_id','scorer','track_index','shift']
        assert not df.duplicated(keys+['background']).any()
        ref=df[df.background.eq('REF')].drop(columns='background')
        alt=df[df.background.eq('ALT')][keys+['signal_sum']].rename(columns={'signal_sum':'alt_sum'})
        joined=ref.rename(columns={'signal_sum':'ref_sum'}).merge(alt,on=keys,validate='one_to_one')
        assert len(joined)*2==len(df)
        joined['effect']=np.log2(1+joined.alt_sum)-np.log2(1+joined.ref_sum)
        joined['low_baseline_sum_lt_1']=joined.ref_sum.lt(1)
        effects.append(joined)
    effect=pd.concat(effects,ignore_index=True)
    effect.to_csv(out/'expression_context_effects.tsv',sep='\t',index=False)
    summary=[]
    for keys,group in effect.groupby(['rsid','endpoint_id','scorer','track_index']):
        assert set(group['shift'])=={-128,0,128}
        row=group[group['shift'].eq(0)].iloc[0].to_dict()
        vals=group.effect
        row.update(effect_min=vals.min(),effect_max=vals.max(),
                   contexts_full=int(group.coverage_status.eq('full').sum()),
                   direction_stable=bool(vals.notna().all() and ((vals>1e-5).all() or (vals<-1e-5).all())),
                   near_zero_all=bool(vals.notna().all() and (vals.abs()<=1e-5).all()),
                   any_low_baseline=bool(group.low_baseline_sum_lt_1.any()),
                   direction_threshold_note='1e-5 numerical threshold, not biological or statistical significance')
        summary.append(row)
    pd.DataFrame(summary).to_csv(out/'expression_endpoint_summary.tsv',sep='\t',index=False)
    validation=dict(status='complete',expected_mutants=786,completed_mutants=completed_mutants,
                    ism_background_tasks=6,expression_tasks=3,expression_endpoint_tracks=len(summary),
                    expression_context_rows=len(effect),full_coverage_context_rows=int(effect.coverage_status.eq('full').sum()),
                    missing_context_rows=int(effect.effect.isna().sum()),controls=controls,
                    limits=['Single AlphaGenome checkpoint; descriptive predictions, not experimental validation',
                            'ISM uses center forward context only; expression has three forward shifts, no RC',
                            'CAGE windows can overlap and cannot uniquely assign transcript or gene',
                            'RNA is exon-union signal, not transcript-specific expression or splice analysis',
                            'Genetic QC and candidate tiers were not overwritten'])
    (out/'VALIDATION.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps({k:v for k,v in validation.items() if k not in ['controls','limits']}))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,required=True)
    main(parser.parse_args().root)
