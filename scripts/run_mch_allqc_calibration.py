#!/usr/bin/env python3
"""Checkpointed, conditional spatial diagnostics for immutable MCH base modules.

These are not tests of causal regulation or a null of no GWAS association.
"""

import argparse
from collections import defaultdict
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from prepare_mch_allqc_ld import NETWORK, read, verify_checkpoint
from prepare_mch_allqc_enrichment import CELLS, METHODS, dump, merged, sha
from run_motif_perturbation_pilot import Intervals, load_pwms, score_batch, score_scalar
from calibrate_motif_spatial_null import Axis, clip_intervals, contains, rng_for, shift_scores, upper_p, wilson


PFMS = Path('/__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt')
STRATEGIES = ('chromosome', 'ld_r2_0.1', 'ld_r2_0.2')
ENDPOINTS = ('genetic_support', 'motif_perturbation')


def feature_balance(observed, reference, pool_sd):
    """Unweighted annotation-hit covariates, not PIP-selected controls."""
    n, expected = float(observed[1]), float(reference[:,1].mean())
    ratio = n/expected if expected > 0 else np.nan
    differences = []
    for k, sd in enumerate(pool_sd):
        actual = observed[k+2]/n if n > 0 else np.nan
        background = reference[:,k+2].sum()/reference[:,1].sum() if expected > 0 else np.nan
        if sd > 0:
            delta = abs(actual-background)/sd
        else:
            delta = 0.0 if actual == background else np.nan
        differences.append(float(delta))
    passed = n >= 20 and .5 <= ratio <= 2 and all(np.isfinite(x) and x <= .2 for x in differences)
    status = 'diagnostic_balance_pass' if passed else (
        'limited_observed_n_lt20' if n < 20 else 'covariate_or_count_balance_review')
    return dict(observed_hit_snvs=int(round(n)), null_mean_hit_snvs=expected,
                hit_count_ratio=ratio, maf_abs_smd=differences[0], gc_abs_smd=differences[1],
                binding_abs_smd=differences[2], background_balance_status=status)


def summarize(values, nref, ncal, pool_sd):
    observed, ref = float(values[0,0]), values[1:1+nref,0]
    pseudo = values[1+nref:1+nref+ncal,0]
    rejection = int((upper_p(ref,pseudo) <= .05).sum())
    low, high = wilson(rejection,ncal)
    sd = float(ref.std(ddof=1))
    status = 'internal_mc_pass' if high <= .075 else 'internal_mc_fail_or_unstable'
    if sd == 0:
        status = 'noninformative' if abs(observed-ref[0]) <= 1e-12 else 'zero_null_variance_review'
    balance = feature_balance(values[0],values[1:1+nref],pool_sd)
    p = float(upper_p(ref,observed))
    result = dict(observed=observed,null_mean=float(ref.mean()),null_sd=sd,
                  p_raw_conditional=p,mc_resolution=1/(nref+1),
                  mc_se=float(np.sqrt(p*(1-p)/(nref+1))),reference_shifts=nref,
                  pseudo_observations=ncal,calibration_status=status,
                  pseudo_reject_005=rejection/ncal,pseudo_005_wilson_low=low,
                  pseudo_005_wilson_high=high,**balance)
    result['technical_diagnostics_pass'] = (status == 'internal_mc_pass' and
        balance['background_balance_status'] == 'diagnostic_balance_pass')
    for column, label in ((5,'locus'),(6,'ld_unit'),(7,'chromosome')):
        remaining = max(0.0,observed-float(values[0,column]))
        result['after_remove_dominant_'+label] = remaining
        result['p_remove_dominant_'+label] = float(upper_p(
            ref-values[1:1+nref,column],remaining))
    return result


def build_groups(data, regions, membership, dnase):
    result = {}
    for size, large in (('ordinary',False),('oversized',True)):
        sub = data.loc[data.oversized.eq(large)]
        for strategy in STRATEGIES:
            column = 'chromosome_unit' if strategy == 'chromosome' else 'locus_unit_r2_'+strategy[6:]
            groups = []
            for unit_id, frame in sub.groupby(column,sort=True):
                chrom = str(frame.hg38_chrom.iloc[0])
                # Keep the complete method-QC regional opportunity, including
                # measured zero/low PIPs. Do not shift into excluded/missing-PIP
                # regions as if those regions had measured zero probabilities.
                if strategy == 'chromosome':
                    selected = regions.loc[regions.chrom.eq(int(chrom)) & regions.oversized.eq(large)]
                else:
                    threshold = float(strategy[6:])
                    ids = membership.loc[membership.threshold.eq(threshold) &
                                         membership.unit_id.eq(unit_id),'locus_id']
                    selected = regions.loc[regions.locus_id.isin(ids) & regions.oversized.eq(large)]
                axes = {}
                for method in METHODS:
                    qc_loci = set(frame.loc[frame[method+'_qc_eligible'],'locus_id'])
                    opportunity = selected.loc[selected.locus_id.isin(qc_loci)]
                    spans = merged(opportunity[['start','end']].to_numpy().tolist())
                    for cell in CELLS:
                        intervals = dnase[cell].data.get('chr'+chrom)
                        clipped = [clip_intervals(intervals,a,b) for a,b in spans]
                        union = merged([tuple(x) for arr in clipped for x in arr])
                        axes[cell,method] = Axis(union)
                nref = 1999 if strategy == 'ld_r2_0.2' else 9999
                fractions = np.r_[0.,rng_for('allqc:'+size+':'+strategy+':'+unit_id+':ref').random(nref),
                                  rng_for('allqc:'+size+':'+strategy+':'+unit_id+':pseudo').random(1000)]
                groups.append(dict(unit_id=unit_id,chrom=chrom,indices=frame.index.to_numpy(),
                                   axes=axes,fractions=fractions,nref=nref,ncal=1000))
            result[size,strategy] = groups
    return result


def signature(run):
    names = ('run_mch_allqc_calibration.py','prepare_mch_allqc_ld.py',
             'prepare_mch_allqc_enrichment.py','run_motif_perturbation_pilot.py',
             'calibrate_motif_spatial_null.py','build_motif_ld_units.py')
    return {**{str(Path(__file__).with_name(n)):sha(Path(__file__).with_name(n)) for n in names},
            str(run/'prepared/COMPLETE.json'):sha(run/'prepared/COMPLETE.json'),
            str(NETWORK/'modules.tsv'):sha(NETWORK/'modules.tsv'),
            str(NETWORK/'program_tracks.tsv.gz'):sha(NETWORK/'program_tracks.tsv.gz'),
            str(NETWORK/'programs.tsv'):sha(NETWORK/'programs.tsv'),str(PFMS):sha(PFMS)}


def main(args):
    prepared = args.run/'prepared'
    verify_checkpoint(prepared,'outputs')
    data = read(prepared/'accessible_variants.tsv.gz',dtype={'hg38_chrom':str})
    for col in ('oversized',*[m+'_qc_eligible' for m in METHODS],*[c+'_accessible' for c in CELLS]):
        if not data[col].isin([True,False]).all():
            raise ValueError('Nonboolean '+col)
    sequences = np.load(prepared/'sequences.npy').tolist()
    if len(sequences) != len(data) or not data.variant_key.is_unique:
        raise ValueError('Sequence/variant cache mismatch')
    for method in METHODS:
        data[method+'_eligible_pip'] = pd.to_numeric(data[method+'_eligible_pip'],errors='coerce')
        if not data[method+'_eligible_pip'].notna().equals(data[method+'_qc_eligible']):
            raise ValueError('PIP eligibility/missing mismatch')
    modules = read(NETWORK/'modules.tsv').set_index(['cell','human_program_id'])
    programs = read(NETWORK/'programs.tsv')
    programs = programs.loc[programs.shard.eq(args.shard)]
    if args.limit:
        programs = programs.head(args.limit)
    tracks = read(NETWORK/'program_tracks.tsv.gz')
    track_map = {(cell,program,chrom):g[['start','end']].to_numpy(dtype=int)
                 for (cell,program,chrom),g in tracks.groupby(['cell','human_program_id','chrom'])}
    receipt = json.loads((NETWORK/'dnase_receipt.json').read_text())
    for item in receipt['files']:
        if sha(item['path']) != item['sha256']:
            raise ValueError('Changed DNase resource')
    dnase = {cell:Intervals([Path(x['path']) for x in receipt['files'] if x['cell'] == cell]) for cell in CELLS}
    regions, membership = read(prepared/'regions.tsv'),read(prepared/'unit_membership.tsv')
    groups = build_groups(data,regions,membership,dnase)
    alts, positions = data.alt.tolist(),data.hg38_pos.to_numpy(dtype=int)-1
    if not np.isfinite(data[['maf','gc51']].to_numpy(dtype=float)).all():
        raise ValueError('Missing matching covariates')
    wanted = {x for value in programs.motif_ids for x in value.split(';') if x}
    pwms = load_pwms(PFMS,wanted)
    sig = signature(args.run)
    for program in programs.itertuples():
        folder = args.run/'shards'/f'p{program.program_index:04d}'
        complete = folder/'COMPLETE.json'
        if complete.exists():
            record = json.loads(complete.read_text())
            if record['signature'] != sig:
                raise ValueError('Changed checkpoint signature')
            for name,digest in record['outputs'].items():
                if sha(folder/record['attempt']/name) != digest:
                    raise ValueError('Changed program output')
            print('VERIFIED_PROGRAM',program.program_index,flush=True)
            continue
        folder.mkdir(parents=True,exist_ok=True)
        attempt = 'attempt_'+os.environ.get('SLURM_JOB_ID','local')
        out = folder/attempt
        out.mkdir(exist_ok=False)
        eligible_cells = [c for c in CELLS if int(modules.loc[c,program.human_program_id].base_edges)>0]
        rows,unit_rows,draws = [],[],{}
        if eligible_cells:
            best = np.zeros((len(data),6))
            maximum = np.full(len(data),-1.0)
            binding, chosen = np.zeros(len(data)),np.full(len(data),'',dtype=object)
            for motif in sorted(program.motif_ids.split(';')):
                pwm = pwms[motif]
                scores = np.vstack([score_batch(sequences[i:i+5000],alts[i:i+5000],pwm)
                                    for i in range(0,len(data),5000)])
                for i in sorted({0,len(data)//2,len(data)-1}):
                    np.testing.assert_allclose(scores[i],score_scalar(sequences[i],alts[i],pwm),atol=1e-10,rtol=0)
                choose = np.abs(scores[:,3]) > maximum+1e-12
                best[choose],maximum[choose],chosen[choose] = scores[choose],np.abs(scores[choose,3]),motif
                binding[choose] = np.maximum(scores[choose,0],scores[choose,1])/pwm.max(axis=1).sum()
            centers = positions+best[:,4]
            covariates = np.column_stack([data.maf.to_numpy(),data.gc51.to_numpy(),binding])
            pd.DataFrame(dict(variant_key=data.variant_key,selected_motif_id=chosen,
                              modulation=best[:,3],center_offset=best[:,4],binding_fraction=binding)).to_csv(
                out/'program_scores.tsv.gz',sep='\t',index=False)
            observed_hits = {}
            for cell in eligible_cells:
                hit,hit_center = np.zeros(len(data),dtype=bool),np.zeros(len(data),dtype=bool)
                for chrom,frame in data.groupby('hg38_chrom',sort=False):
                    ix = frame.index.to_numpy()
                    track = track_map.get((cell,program.human_program_id,'chr'+chrom),np.empty((0,2),dtype=int))
                    hit[ix] = contains(track,positions[ix])
                    hit_center[ix] = contains(track,centers[ix]) & dnase[cell].contains('chr'+chrom,centers[ix])
                observed_hits[cell] = (hit,hit & hit_center)
            for size in ('ordinary','oversized'):
                stratum = data.oversized.eq(size=='oversized').to_numpy()
                for strategy in STRATEGIES:
                    group_column = 'chromosome_unit' if strategy=='chromosome' else 'locus_unit_r2_'+strategy[6:]
                    for cell in eligible_cells:
                        for method in METHODS:
                            method_eligible = data[method+'_qc_eligible'].to_numpy() & stratum
                            pip = data[method+'_eligible_pip'].to_numpy(dtype=float)
                            for ei,endpoint in enumerate(ENDPOINTS):
                                use = method_eligible & data[cell+'_accessible'].to_numpy()
                                axis_ok = np.zeros(len(data),dtype=bool)
                                for group in groups[size,strategy]:
                                    ii,axis = group['indices'],group['axes'][cell,method]
                                    ok = np.isfinite(axis.map(positions[ii]))
                                    if ei:
                                        ok &= np.isfinite(axis.map(centers[ii]))
                                    axis_ok[ii] = ok
                                use &= axis_ok
                                effect = np.abs(best[:,3]) if ei else np.ones(len(data))
                                obs_ix = np.flatnonzero(use & observed_hits[cell][ei])
                                obs_mass = pip[obs_ix]*effect[obs_ix]
                                observations = pd.DataFrame(dict(locus=data.locus_id.iloc[obs_ix].to_numpy(),
                                    unit=data[group_column].iloc[obs_ix].to_numpy(),
                                    chrom=data.hg38_chrom.iloc[obs_ix].to_numpy(),mass=obs_mass))
                                tops,distributions = {},{}
                                for key in ('locus','unit','chrom'):
                                    summed = observations.groupby(key,sort=True).mass.sum()
                                    positive = summed[summed>0]
                                    tops[key] = str(summed.idxmax()) if len(positive) else ''
                                    distributions[key] = positive
                                nref,ncal = (1999 if strategy=='ld_r2_0.2' else 9999),1000
                                total = np.zeros((1+nref+ncal,8))
                                for group in groups[size,strategy]:
                                    ii,axis = group['indices'],group['axes'][cell,method]
                                    track = track_map.get((cell,program.human_program_id,'chr'+group['chrom']))
                                    if not axis.length or track is None:
                                        continue
                                    track = axis.track(clip_intervals(track,axis.intervals[0,0],axis.intervals[-1,1]))
                                    if not len(track):
                                        continue
                                    ax = axis.map(positions[ii])
                                    ac = axis.map(centers[ii]) if ei else ax
                                    valid = use[ii] & np.isfinite(ax) & np.isfinite(ac)
                                    jj = ii[valid]
                                    if not len(jj):
                                        continue
                                    # Missing PIPs are excluded by an explicit mask,
                                    # not converted to observed zero probabilities.
                                    mass = pip[jj]*effect[jj]
                                    w = np.column_stack([mass,np.ones(len(jj)),covariates[jj],
                                        mass*(data.locus_id.iloc[jj].to_numpy()==tops['locus']),
                                        mass*(group['unit_id']==tops['unit']),
                                        mass*(group['chrom']==tops['chrom'])])
                                    value = shift_scores(ax[valid],ac[valid],w,track,axis.length,group['fractions'])
                                    total += value
                                    unit_rows.append(dict(program_index=program.program_index,cell=cell,method=method,
                                        region_class=size,strategy=strategy,endpoint=endpoint,unit_id=group['unit_id'],
                                        observed=float(value[0,0]),null_mean=float(value[1:1+nref,0].mean()),
                                        eligible_pool_snvs=len(jj),axis_bp=axis.length))
                                np.testing.assert_allclose(total[0,0],obs_mass.sum(),atol=1e-9,rtol=1e-10)
                                pool_sd = covariates[use].std(axis=0) if use.any() else np.zeros(3)
                                info = summarize(total,nref,ncal,pool_sd)
                                if not use.any():
                                    info['calibration_status'] = 'no_eligible_method_snvs_not_observed_zero'
                                    info['technical_diagnostics_pass'] = False
                                case = f't{len(rows):04d}'
                                draws[case] = total[:,[0,5,6,7]]
                                units_positive = distributions['unit']
                                mass_sum = float(units_positive.sum())
                                rows.append(dict(case_id=case,trait='MCH',program_index=program.program_index,
                                    human_program_id=program.human_program_id,human_tf_symbols=program.human_tf_symbols,
                                    cell=cell,method=method,region_class=size,strategy=strategy,endpoint=endpoint,
                                    eligible_pool_snvs=int(use.sum()),contributing_loci=len(distributions['locus']),
                                    contributing_ld_units=len(units_positive),dominant_locus=tops['locus'],
                                    dominant_ld_unit=tops['unit'],dominant_chromosome=tops['chrom'],
                                    dominant_locus_share=float(distributions['locus'].max()/mass_sum) if mass_sum>0 else np.nan,
                                    dominant_ld_unit_share=float(units_positive.max()/mass_sum) if mass_sum>0 else np.nan,
                                    effective_ld_units=float(mass_sum**2/(units_positive**2).sum()) if mass_sum>0 else np.nan,
                                    biological_exchangeability_validated=False,
                                    claim='conditional_spatial_diagnostic_not_causal_enrichment',**info))
        pd.DataFrame(rows).to_csv(out/'tests.tsv',sep='\t',index=False)
        pd.DataFrame(unit_rows).to_csv(out/'unit_contributions.tsv.gz',sep='\t',index=False)
        np.savez_compressed(out/'null_draws.npz',**draws)
        dump(complete,dict(program_index=int(program.program_index),human_program_id=program.human_program_id,
            signature=sig,attempt=attempt,tests=len(rows),
            outputs={p.name:sha(p) for p in out.iterdir() if p.is_file()}))
        print('PROGRAM_COMPLETE',program.program_index,program.human_tf_symbols,len(rows),flush=True)
    print('SHARD_COMPLETE',args.shard,flush=True)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',type=Path,required=True)
    parser.add_argument('--shard',type=int,required=True,choices=range(32))
    parser.add_argument('--limit',type=int,default=0)
    main(parser.parse_args())
