#!/usr/bin/env python3
"""Checkpointed per-program site backgrounds and LD-aware conditional tests."""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from eregulon_calibration_common import (RUN, OLD, PREVIOUS, SOURCE, PFMS, CELLS,
                                         TRAITS, METHODS, read, sha, tail_summary)
from run_motif_perturbation_pilot import Intervals, load_pwms, score_batch, score_scalar
from calibrate_motif_spatial_null import Axis, clip_intervals, rng_for, shift_scores, upper_p, wilson

ENDPOINTS = ('base_eRegulon', 'FOODIE_TF_extension')
N_REF, N_CAL, N_CHR = 9999, 1000, 1999
DRAW_COUNT = 1 + N_REF + N_CAL + N_CHR


def evaluate_draws(values, largest, unit_values):
    observed, ref = float(values[0]), values[1:1+N_REF]
    pseudo = values[1+N_REF:1+N_REF+N_CAL]
    pseudo_p = upper_p(ref, pseudo)
    n05 = int((pseudo_p <= .05).sum())
    lower, upper = wilson(n05, N_CAL)
    p = float(upper_p(ref, observed))
    sd = float(ref.std(ddof=1))
    status = 'internal_mc_pass' if upper <= .075 else 'internal_mc_fail_or_unstable'
    if sd == 0:
        status = 'noninformative' if observed == ref[0] else 'zero_null_variance_review'
    contributions = np.asarray(unit_values)
    total = contributions.sum()
    assert abs(total-observed) < 1e-8
    return dict(observed=observed, null_mean=float(ref.mean()), null_sd=sd,
                null_q95=float(np.quantile(ref,.95)), p_raw_mc_for_audit=p,
                p_spatial_conditional=p if status=='internal_mc_pass' else np.nan,
                mc_se=float(np.sqrt(p*(1-p)/(N_REF+1))), mc_resolution=1/(N_REF+1),
                calibration_status=status, calibration_reject_005=n05/N_CAL,
                calibration_005_wilson_low=lower, calibration_005_wilson_high=upper,
                calibration_reject_001=float((pseudo_p <= .01).mean()),
                contributing_units=int((contributions>0).sum()),
                dominant_unit_share=float(contributions.max()/total) if total>0 else np.nan,
                effective_units=float(total**2/(contributions**2).sum()) if total>0 else np.nan,
                p_remove_dominant_unit=float(upper_p(ref-largest[1:1+N_REF],observed-largest[0])),
                after_remove_dominant=float(observed-largest[0]),
                p_chromosome_coupled=float(upper_p(values[1+N_REF+N_CAL:],observed)),
                biological_exchangeability_validated=False)


def main(args):
    assert (RUN/'base/COMPLETE.json').exists()
    prepared = RUN/'prepared'/args.trait
    assert (prepared/'COMPLETE.json').exists()
    variants = read(prepared/'variants.tsv.gz')
    sequences = np.load(prepared/'sequences.npy').tolist()
    alts = variants.alt.tolist()
    vi = {k:i for i,k in enumerate(variants.variant_key)}
    targets = read(prepared/'targets.tsv.gz',dtype={'hg38_chrom':str})
    target_keys = sorted(set(targets.variant_key))
    ti = np.array([vi[k] for k in target_keys])
    tmeta = targets.drop_duplicates('variant_key').set_index('variant_key').loc[target_keys]
    weights = targets.pivot(index='variant_key',columns='method',values='pip').reindex(index=target_keys,columns=METHODS).fillna(0).to_numpy()
    assert (weights >= 0).all() and (weights <= 1).all()
    membership = read(PREVIOUS/'ld'/args.trait/'unit_membership.tsv',dtype={'chrom':str})
    membership = membership.loc[membership.threshold.eq(.1)]
    unit_ids = tmeta.locus_id.map(membership.set_index('locus_id').unit_id)
    assert unit_ids.notna().all()
    modules = read(RUN/'base/modules.tsv').set_index(['cell','human_program_id'])
    programs = read(RUN/'base/programs.tsv')
    programs = programs.loc[programs.shard.eq(args.shard)]
    if args.limit:
        programs = programs.head(args.limit)
    tracks = read(RUN/'base/program_tracks.tsv.gz')
    track_map = {(c,p,ch):g[['start','end']].to_numpy() for (c,p,ch),g in tracks.groupby(['cell','human_program_id','chrom'])}
    receipt = json.loads((RUN/'base/dnase_receipt.json').read_text())
    dnase, foodie = {}, {}
    for cell in CELLS:
        dnase[cell] = Intervals([Path(r['path']) for r in receipt['files'] if r['cell']==cell])
        foodie[cell] = Intervals([SOURCE/'input'/f'{cell}_NDR_Called_Footprints.bed'])
    pairs = read(prepared/'site_pairs.tsv.gz')
    pair_map = {(m,k):np.array([vi[c] for c in g.control]) for (m,k),g in pairs.groupby(['method','target'],sort=False)}
    site = read(prepared/'site_variant_cells.tsv.gz')
    site_cells = {k:set(g.cell) for k,g in site.groupby('variant_key') if k in vi}
    site_methods = [(row.method,row.variant_key,vi[row.variant_key]) for row in targets.itertuples() if row.variant_key in site_cells]
    # Audit old full-panel scores for every shared candidate, not just a sentinel.
    old_scores = read(OLD/'evidence/all_resolved_motif_allele_scores.tsv.gz')
    old_scores = old_scores.loc[old_scores.variant_key.isin(vi)]
    old_motif = {m:g.set_index('variant_key') for m,g in old_scores.groupby('motif_id')}
    wanted_motifs = set(';'.join(programs.motif_ids).split(';'))
    pwms = load_pwms(PFMS,wanted_motifs)
    units = []
    for uid in sorted(set(unit_ids)):
        ii = np.where(unit_ids.to_numpy()==uid)[0]
        metadata = membership.loc[membership.unit_id.eq(uid)].iloc[0]
        chrom = 'chr'+str(metadata.chrom).removeprefix('chr')
        start,end = int(metadata.unit_start),int(metadata.unit_end)
        fractions = np.r_[0.,rng_for(args.trait+uid+':reference').random(N_REF),
                          rng_for(args.trait+uid+':calibration').random(N_CAL),
                          rng_for(args.trait+chrom+':chromosome').random(N_CHR)]
        axes = {c:Axis(clip_intervals(dnase[c].data.get(chrom),start,end)) for c in CELLS}
        units.append((uid,ii,chrom,start,end,fractions,axes))
    signature = {str(p):sha(p) for p in [Path(__file__), Path(__file__).with_name('eregulon_calibration_common.py'),
                 Path(__file__).with_name('run_motif_perturbation_pilot.py'),Path(__file__).with_name('calibrate_motif_spatial_null.py'),
                 prepared/'COMPLETE.json',prepared/'input_manifest.json',RUN/'base/input_manifest.json']}
    shard_root = RUN/'shards'/args.trait/f'shard{args.shard:02d}'
    shard_root.mkdir(parents=True,exist_ok=True)
    for program in programs.itertuples():
        folder=shard_root/f'p{program.program_index:04d}'
        complete=folder/'COMPLETE.json'
        if complete.exists():
            record=json.loads(complete.read_text())
            assert record['signature']==signature
            for filename,digest in record['outputs'].items():
                assert sha(folder/record['attempt']/filename)==digest
            print(f'{args.trait} p{program.program_index}: verified checkpoint',flush=True)
            continue
        folder.mkdir(exist_ok=True)
        attempt='attempt_'+os.environ.get('SLURM_JOB_ID','local')
        out=folder/attempt
        out.mkdir(exist_ok=False)
        best=np.zeros((len(variants),6)); chosen=np.full(len(variants),'',dtype=object)
        best_abs=np.full(len(variants),-1.)
        site_rows=[]; target_score_parts=[]; compared=0
        for motif in program.motif_ids.split(';'):
            pwm=pwms[motif]
            score=np.vstack([score_batch(sequences[i:i+10000],alts[i:i+10000],pwm) for i in range(0,len(sequences),10000)])
            for i in sorted(set([0,len(sequences)//2,len(sequences)-1])):
                np.testing.assert_allclose(score[i],score_scalar(sequences[i],alts[i],pwm),atol=1e-10,rtol=0)
            old=old_motif[motif]
            indices=[vi[k] for k in old.index]
            np.testing.assert_allclose(score[indices],old[['ref_score','alt_score','delta_alt_ref','modulation','center_offset','reverse_strand']],atol=1e-10,rtol=0)
            compared+=len(old)
            binding=np.maximum(score[:,0],score[:,1])/pwm.max(axis=1).sum()
            choose=np.abs(score[:,3])>best_abs+1e-12
            best[choose]=score[choose];chosen[choose]=motif;best_abs[choose]=np.abs(score[choose,3])
            hits={}
            for cell in CELLS:
                hit=np.zeros(len(variants),dtype=bool)
                for chrom,group in variants.groupby('chrom',sort=False):
                    ix=group.index.to_numpy();pos=group.pos0.to_numpy()
                    hit[ix]=dnase[cell].contains(chrom,pos)&dnase[cell].contains(chrom,pos+score[ix,4])
                hits[cell]=hit
            for method,key,i in site_methods:
                controls=pair_map.get((method,key),np.array([],dtype=int))
                controls=controls[np.abs(binding[controls]-binding[i]) <= .1+1e-12]
                unconditional=tail_summary(abs(score[i,3]),np.abs(score[controls,3]))
                for cell in sorted(site_cells[key]):
                    matched=controls[hits[cell][controls]==hits[cell][i]]
                    info=tail_summary(abs(score[i,3]),np.abs(score[matched,3]))
                    site_rows.append(dict(trait=args.trait,method=method,cell=cell,variant_key=key,
                                          motif_id=motif,human_program_id=program.human_program_id,
                                          observed_modulation=score[i,3],binding_fraction=binding[i],
                                          target_in_DNase=bool(hits[cell][i]),**info,
                                          binding_only_n=unconditional['n_controls'],
                                          binding_only_tail_rank=unconditional['empirical_tail_rank']))
            saved=pd.DataFrame(score[ti],columns=['ref_score','alt_score','delta_alt_ref','modulation','center_offset','reverse_strand'])
            saved.insert(0,'variant_key',target_keys);saved.insert(1,'motif_id',motif)
            target_score_parts.append(saved)
        pd.DataFrame(site_rows).to_csv(out/'site_background.tsv.gz',sep='\t',index=False)
        pd.concat(target_score_parts,ignore_index=True).to_csv(out/'target_scores.tsv.gz',sep='\t',index=False)
        # Program score is a max across its profiles, applied identically to all targets.
        total=np.zeros((3,2,DRAW_COUNT,2)); largest=np.zeros_like(total)
        top_ids={}; contributions=[]; coverage=[]
        for uid,ii,chrom,start,end,fractions,axes in units:
            global_i=ti[ii];x=variants.iloc[global_i].pos0.to_numpy()
            centers=x+best[global_i,4];weights_unit=weights[ii]*np.abs(best[global_i,3,None])
            for ci,cell in enumerate(CELLS):
                mod=modules.loc[cell,program.human_program_id]
                if not mod.tf_expressed_both_reps:
                    continue
                axis=axes[cell];ax,ac=axis.map(x),axis.map(centers)
                valid=np.isfinite(ax)&np.isfinite(ac)
                coverage.append(dict(unit_id=uid,cell=cell,target_snvs=len(ii),dnase_eligible_snvs=int(valid.sum())))
                for ei,endpoint in enumerate(ENDPOINTS):
                    if endpoint=='base_eRegulon' and mod.base_edges==0:
                        continue
                    intervals=(track_map.get((cell,program.human_program_id,chrom)) if ei==0 else foodie[cell].data.get(chrom))
                    track=axis.track(clip_intervals(intervals,start,end))
                    value=shift_scores(ax[valid],ac[valid],weights_unit[valid],track,axis.length,fractions)
                    total[ci,ei]+=value
                    for mi,method in enumerate(METHODS):
                        if value[0,mi]>largest[ci,ei,0,mi]:
                            largest[ci,ei,:,mi]=value[:,mi]
                            top_ids[ci,ei,mi]=uid
                        contributions.append(dict(cell=cell,endpoint=endpoint,method=method,unit_id=uid,
                                                  observed=float(value[0,mi]),null_mean=float(value[1:1+N_REF,mi].mean())))
        contribution_df=pd.DataFrame(contributions,columns=['cell','endpoint','method','unit_id','observed','null_mean'])
        rows=[]
        for ci,cell in enumerate(CELLS):
            mod=modules.loc[cell,program.human_program_id]
            for ei,endpoint in enumerate(ENDPOINTS):
                if not mod.tf_expressed_both_reps or (ei==0 and mod.base_edges==0):
                    continue
                for mi,method in enumerate(METHODS):
                    u=contribution_df.loc[contribution_df.cell.eq(cell)&contribution_df.endpoint.eq(endpoint)&contribution_df.method.eq(method)]
                    info=evaluate_draws(total[ci,ei,:,mi],largest[ci,ei,:,mi],u.observed.to_numpy())
                    rows.append(dict(trait=args.trait,cell=cell,method=method,endpoint=endpoint,
                                     human_program_id=program.human_program_id,human_tf_symbols=program.human_tf_symbols,
                                     program_index=program.program_index,dominant_unit=top_ids.get((ci,ei,mi),''),**info))
        pd.DataFrame(rows).to_csv(out/'program_tests.tsv',sep='\t',index=False)
        contribution_df.to_csv(out/'unit_contributions.tsv.gz',sep='\t',index=False)
        pd.DataFrame(coverage).to_csv(out/'axis_coverage.tsv.gz',sep='\t',index=False)
        np.savez_compressed(out/'null_draws.npz',total=total,largest=largest)
        outputs={p.name:sha(p) for p in out.iterdir() if p.is_file()}
        result=dict(trait=args.trait,program_index=program.program_index,human_program_id=program.human_program_id,
                    motif_ids=program.motif_ids,site_rows=len(site_rows),program_tests=len(rows),
                    old_score_comparisons=compared,signature=signature,attempt=attempt,outputs=outputs)
        complete.write_text(json.dumps(result,indent=2)+'\n')
        print(f'{args.trait} p{program.program_index} {program.human_tf_symbols}: {len(site_rows)} site rows, {len(rows)} tests',flush=True)
    print('Requested program shard complete',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trait',choices=TRAITS,required=True)
    p.add_argument('--shard',type=int,required=True)
    p.add_argument('--limit',type=int,default=0)
    main(p.parse_args())
