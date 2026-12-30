#!/usr/bin/env python3
"""Jointly stratified annotation rotations; exploratory conditional sensitivity.

No independent SNP shuffle, PIP imputation, or biological FDR claim. Cyclic
rank patterns are retained within strata, NOT physical footprint spacing.
"""

import argparse
import json
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd

from prepare_mch_allqc_enrichment import CELLS, METHODS, dump, sha
from prepare_mch_allqc_ld import NETWORK, read, verify_checkpoint
from run_mch_allqc_calibration import (
    ENDPOINTS, STRATEGIES, build_groups, summarize,
)
from run_motif_perturbation_pilot import Intervals, MAF_BINS, mutation
from calibrate_motif_spatial_null import contains


OLD = Path('/__vartfbridge__/work/varTFBridge/foodie_mch_allqc_ld_calibration_20261025')
SETTINGS = {'strict': (2, .05), 'coarse_sensitivity': (4, .10)}


def rotation_table(labels, weights):
    """All cyclic label rotations via ordinary FFT cross-correlation."""
    labels = np.asarray(labels, dtype=float)
    weights = np.asarray(weights, dtype=float)
    if not len(labels):
        return np.zeros((0, weights.shape[1]))
    table = np.fft.irfft(
        np.fft.rfft(weights, axis=0) * np.conj(np.fft.rfft(labels))[:, None],
        n=len(labels), axis=0,
    )
    np.testing.assert_allclose(table[0], labels @ weights, atol=1e-9, rtol=1e-10)
    # Deterministic scalar checks also cover odd lengths and rotation sign.
    for offset in sorted({0, len(labels)//2, len(labels)-1}):
        np.testing.assert_allclose(table[offset], np.roll(labels, offset) @ weights,
                                   atol=1e-9, rtol=1e-10)
    return table


def cyclic_period(labels):
    n = len(labels)
    if not n or np.all(labels == labels[0]):
        return 1
    divisors = set()
    for d in range(1, math.isqrt(n)+1):
        if n % d == 0:
            divisors.update((d, n//d))
    return next(d for d in sorted(divisors) if np.array_equal(labels, np.roll(labels, d)))


def joint_strata(gc, binding, maf, motif, setting):
    gc_width, binding_width = SETTINGS[setting]
    if not np.isfinite(np.column_stack([gc, binding, maf])).all():
        raise ValueError('Nonfinite matching covariate')
    gc_count = np.rint(np.asarray(gc)*51).astype(int)
    np.testing.assert_allclose(gc_count/51, gc, atol=1e-10, rtol=0)
    gc_bin = gc_count//gc_width
    binding_bin = np.floor(np.asarray(binding)/binding_width+1e-12).astype(int)
    maf_bin = np.clip(np.searchsorted(MAF_BINS, maf, side='right')-1, 0, len(MAF_BINS)-2)
    codes = pd.DataFrame(dict(gc=gc_bin, binding=binding_bin, maf=maf_bin,
                              motif=np.asarray(motif, dtype=str)))
    return pd.factorize(pd.MultiIndex.from_frame(codes), sort=True)[0]


def rotated_unit(indices, codes, labels, weights, fractions):
    """One shared offset fraction per unit; exact joint-bin target counts."""
    result = np.zeros((len(fractions), weights.shape[1]))
    support = dict(pool_snvs=len(indices), target_snvs=0, movable_target_snvs=0,
                   observed_mass=0., movable_observed_mass=0., frozen_observed_mass=0.,
                   strata=0, movable_strata=0, min_nonzero_control_count=None)
    strata_rows = []
    if not len(indices):
        return result, support, strata_rows
    for code in np.unique(codes[indices]):
        ii = indices[codes[indices] == code]
        h, w = labels[ii], weights[ii]
        k = int(h.sum())
        if not k:
            continue
        n, controls = len(ii), len(ii)-k
        support['strata'] += 1
        support['target_snvs'] += k
        mass = float(h @ w[:, 0])
        support['observed_mass'] += mass
        movable = controls > 0
        if movable:
            support['movable_strata'] += 1
            support['movable_target_snvs'] += k
            support['movable_observed_mass'] += mass
            old_min = support['min_nonzero_control_count']
            support['min_nonzero_control_count'] = min(controls, old_min) if old_min is not None else controls
            table = rotation_table(h, w)
            offsets = np.floor(fractions*n).astype(int)
            result += table[offsets]
            period = cyclic_period(h)
        else:
            # Frozen targets remain in every draw, not silently discarded.
            result += h @ w
            support['frozen_observed_mass'] += mass
            period = 1
        strata_rows.append(dict(stratum_code=int(code), pool_snvs=n, target_snvs=k,
                                unannotated_control_snvs=controls, movable=movable,
                                cyclic_patterns=period, observed_mass=mass,
                                maf_min=float(w[:,2].min()),maf_max=float(w[:,2].max()),
                                gc_min=float(w[:,3].min()),gc_max=float(w[:,3].max()),
                                binding_min=float(w[:,4].min()),binding_max=float(w[:,4].max())))
    result[0] = labels[indices] @ weights[indices]
    np.testing.assert_allclose(result[:, 1], support['target_snvs'], atol=1e-8, rtol=0)
    return result, support, strata_rows


def support_totals(parts, observed):
    target = sum(x['target_snvs'] for x in parts)
    movable = sum(x['movable_target_snvs'] for x in parts)
    mass = sum(x['movable_observed_mass'] for x in parts)
    return dict(target_snvs=target, movable_target_snvs=movable,
                frozen_target_snvs=target-movable,
                movable_target_fraction=movable/target if target else np.nan,
                movable_statistic_fraction=mass/observed if observed > 0 else np.nan,
                frozen_observed_mass=sum(x['frozen_observed_mass'] for x in parts))


def readiness(info, support):
    return bool(info['technical_diagnostics_pass'] and
                support['movable_target_fraction'] >= .8 and
                support['movable_statistic_fraction'] >= .8)


def source_program(program_index):
    folder = OLD/'shards'/f'p{program_index:04d}'
    record = json.loads((folder/'COMPLETE.json').read_text())
    for path, digest in record['signature'].items():
        if sha(path) != digest:
            raise ValueError('Changed spatial input: '+path)
    attempt = folder/record['attempt']
    for name, digest in record['outputs'].items():
        if sha(attempt/name) != digest:
            raise ValueError('Changed spatial output: '+str(attempt/name))
    return attempt, record


def input_signature():
    files = [Path(__file__), Path(__file__).with_name('run_mch_allqc_calibration.py'),
             Path(__file__).with_name('prepare_mch_allqc_ld.py'),
             Path(__file__).with_name('prepare_mch_allqc_enrichment.py'),
             Path(__file__).with_name('run_motif_perturbation_pilot.py'),
             Path(__file__).with_name('calibrate_motif_spatial_null.py'),
             OLD/'prepared/COMPLETE.json', NETWORK/'programs.tsv',
             NETWORK/'modules.tsv', NETWORK/'program_tracks.tsv.gz']
    return {str(p): sha(p) for p in files}


def main(args):
    verify_checkpoint(OLD/'prepared', 'outputs')
    data = read(OLD/'prepared/accessible_variants.tsv.gz', dtype={'hg38_chrom': str})
    for method in METHODS:
        col = method+'_eligible_pip'
        data[col] = pd.to_numeric(data[col], errors='coerce')
        if not data[col].notna().equals(data[method+'_qc_eligible']):
            raise ValueError('PIP missingness/eligibility mismatch')
    positions = data.hg38_pos.to_numpy(dtype=int)-1
    substitutions = np.array([mutation(r,a) for r,a in zip(data.ref,data.alt)])
    substitution_classes = sorted(set(substitutions))
    mutation_indicators = np.column_stack([substitutions == x for x in substitution_classes]).astype(float)
    modules = read(NETWORK/'modules.tsv').set_index(['cell', 'human_program_id'])
    programs = read(NETWORK/'programs.tsv')
    if args.programs:
        programs = programs.loc[programs.program_index.isin(args.programs)]
    else:
        programs = programs.loc[programs.shard.eq(args.shard)]
    tracks = read(NETWORK/'program_tracks.tsv.gz')
    track_map = {(c,p,ch): g[['start','end']].to_numpy(dtype=int)
                 for (c,p,ch),g in tracks.groupby(['cell','human_program_id','chrom'])}
    receipt = json.loads((NETWORK/'dnase_receipt.json').read_text())
    for item in receipt['files']:
        if sha(item['path']) != item['sha256']:
            raise ValueError('Changed DNase resource')
    dnase = {c: Intervals([Path(x['path']) for x in receipt['files'] if x['cell'] == c]) for c in CELLS}
    groups = build_groups(data, read(OLD/'prepared/regions.tsv'),
                          read(OLD/'prepared/unit_membership.tsv'), dnase)
    signature = input_signature()
    # Stable position order within every unit/stratum, including multiallelic ties.
    order = np.lexsort((data.variant_key.to_numpy(), positions))
    rank = np.empty(len(data), dtype=int)
    rank[order] = np.arange(len(data))
    for program in programs.itertuples():
        folder = args.run/'shards'/f'p{program.program_index:04d}'
        complete = folder/'COMPLETE.json'
        if complete.exists():
            record = json.loads(complete.read_text())
            if record['signature'] != signature:
                raise ValueError('Changed matched checkpoint inputs')
            for name, digest in record['outputs'].items():
                if sha(folder/record['attempt']/name) != digest:
                    raise ValueError('Changed matched output')
            print('VERIFIED_MATCHED_PROGRAM', program.program_index, flush=True)
            continue
        source, previous = source_program(program.program_index)
        eligible_cells = [c for c in CELLS if int(modules.loc[c,program.human_program_id].base_edges) > 0]
        if args.k562_only:
            eligible_cells = [c for c in eligible_cells if c == 'K562']
        # K562-only exploratory smoke outputs must never masquerade as full checkpoints.
        folder.mkdir(parents=True, exist_ok=True)
        attempt = 'attempt_'+os.environ.get('SLURM_JOB_ID', 'local')
        out = folder/attempt
        out.mkdir(exist_ok=False)
        rows, unit_rows, bin_rows, draws = [], [], [], {}
        if eligible_cells:
            scores = read(source/'program_scores.tsv.gz').set_index('variant_key').reindex(data.variant_key)
            if scores.selected_motif_id.isna().any() or len(scores) != len(data):
                raise ValueError('Incomplete source scores')
            spatial = read(source/'tests.tsv')
            binding = scores.binding_fraction.to_numpy(dtype=float)
            centers = positions+scores.center_offset.to_numpy(dtype=float)
            covariates = np.column_stack([data.maf.to_numpy(), data.gc51.to_numpy(), binding])
            codes = {setting: joint_strata(data.gc51.to_numpy(), binding, data.maf.to_numpy(),
                                           scores.selected_motif_id.to_numpy(), setting)
                     for setting in SETTINGS}
            hits = {}
            for cell in eligible_cells:
                point_hit, center_hit = np.zeros(len(data), dtype=bool), np.zeros(len(data), dtype=bool)
                for chrom, frame in data.groupby('hg38_chrom', sort=False):
                    ix = frame.index.to_numpy()
                    track = track_map.get((cell, program.human_program_id, 'chr'+chrom), np.empty((0,2), dtype=int))
                    point_hit[ix] = contains(track, positions[ix])
                    center_hit[ix] = contains(track, centers[ix])
                hits[cell] = (point_hit, point_hit & center_hit)
            for size in ('ordinary', 'oversized'):
                for strategy in STRATEGIES:
                    group_col = 'chromosome_unit' if strategy == 'chromosome' else 'locus_unit_r2_'+strategy[6:]
                    nref, ncal = (1999 if strategy == 'ld_r2_0.2' else 9999), 1000
                    for cell in eligible_cells:
                        for method in METHODS:
                            pip = data[method+'_eligible_pip'].to_numpy(dtype=float)
                            for ei, endpoint in enumerate(ENDPOINTS):
                                pool = np.zeros(len(data), dtype=bool)
                                eligible_groups = []
                                for group in groups[size,strategy]:
                                    ii, axis = group['indices'], group['axes'][cell,method]
                                    use = data[method+'_qc_eligible'].to_numpy()[ii] & np.isfinite(axis.map(positions[ii]))
                                    if ei:
                                        use &= np.isfinite(axis.map(centers[ii]))
                                    jj = ii[use]
                                    jj = jj[np.argsort(rank[jj])]
                                    pool[jj] = True
                                    eligible_groups.append((group,jj))
                                labels = hits[cell][ei].astype(float)
                                effect = np.abs(scores.modulation.to_numpy()) if ei else np.ones(len(data))
                                target = pool & labels.astype(bool)
                                # Never fill absent PIP: finite values enter only through pool.
                                mass = np.zeros(len(data))
                                mass[pool] = pip[pool]*effect[pool]
                                observed = float(mass[target].sum())
                                selected = pd.DataFrame(dict(locus=data.loc[target,'locus_id'].to_numpy(),
                                    unit=data.loc[target,group_col].to_numpy(), chrom=data.loc[target,'hg38_chrom'].to_numpy(),
                                    mass=mass[target]))
                                tops, contributions = {}, {}
                                for key in ('locus','unit','chrom'):
                                    summed = selected.groupby(key, sort=True).mass.sum()
                                    positive = summed[summed > 0]
                                    tops[key] = str(summed.idxmax()) if len(positive) else ''
                                    contributions[key] = positive
                                weights = np.column_stack([mass, np.ones(len(data)), covariates,
                                    mass*(data.locus_id.to_numpy()==tops['locus']),
                                    mass*(data[group_col].to_numpy()==tops['unit']),
                                    mass*(data.hg38_chrom.to_numpy()==tops['chrom']),mutation_indicators])
                                old_case = spatial.loc[spatial.cell.eq(cell)&spatial.method.eq(method)&
                                    spatial.region_class.eq(size)&spatial.strategy.eq(strategy)&spatial.endpoint.eq(endpoint)]
                                if len(old_case) != 1:
                                    raise ValueError('Ambiguous spatial comparison')
                                np.testing.assert_allclose(old_case.observed.iloc[0], observed, atol=1e-9, rtol=1e-10)
                                if int(old_case.eligible_pool_snvs.iloc[0]) != int(pool.sum()):
                                    raise ValueError('Changed spatial/matched pool')
                                for setting, strata in codes.items():
                                    shape = (1+nref+ncal,weights.shape[1])
                                    total, rematched = np.zeros(shape), np.zeros(shape)
                                    supports, remaining_supports = [], []
                                    case_id = f't{len(rows):04d}'
                                    for group, ii in eligible_groups:
                                        values, support, bins = rotated_unit(ii,strata,labels,weights,group['fractions'])
                                        total += values
                                        supports.append(support)
                                        remaining = ii[data.locus_id.to_numpy()[ii] != tops['locus']]
                                        removed_values, removed_support, _ = rotated_unit(
                                            remaining,strata,labels,weights,group['fractions'])
                                        rematched += removed_values
                                        remaining_supports.append(removed_support)
                                        unit_rows.append(dict(case_id=case_id,unit_id=group['unit_id'],
                                            observed=float(values[0,0]),null_mean=float(values[1:1+nref,0].mean()),**support))
                                        bin_rows.extend(dict(case_id=case_id,unit_id=group['unit_id'],**b) for b in bins)
                                    np.testing.assert_allclose(total[0,0], observed, atol=1e-9, rtol=1e-10)
                                    pool_sd = covariates[pool].std(axis=0) if pool.any() else np.zeros(3)
                                    info = summarize(total,nref,ncal,pool_sd)
                                    support = support_totals(supports,observed)
                                    keep_pool = pool & data.locus_id.ne(tops['locus']).to_numpy()
                                    remaining_sd = covariates[keep_pool].std(axis=0) if keep_pool.any() else np.zeros(3)
                                    remaining_info = summarize(rematched,nref,ncal,remaining_sd)
                                    remaining_support = support_totals(remaining_supports,float(rematched[0,0]))
                                    np.testing.assert_allclose(rematched[0,0],info['after_remove_dominant_locus'],atol=1e-9)
                                    if not pool.any():
                                        info['calibration_status'] = 'no_eligible_method_snvs_not_observed_zero'
                                        info['technical_diagnostics_pass'] = False
                                    eligible_ready = readiness(info,support)
                                    removed_ready = readiness(remaining_info,remaining_support)
                                    mutation_difference = (float(np.abs(total[0,8:]/total[0,1] -
                                        total[1:1+nref,8:].sum(axis=0)/total[1:1+nref,1].sum()).max())
                                        if total[0,1] > 0 else np.nan)
                                    draws[case_id] = np.column_stack([total[:,[0,5,6,7]],rematched[:,0]])
                                    rows.append(dict(case_id=case_id,trait='MCH',program_index=program.program_index,
                                        human_program_id=program.human_program_id,human_tf_symbols=program.human_tf_symbols,
                                        cell=cell,cell_role='primary' if cell=='K562' else 'comparison',method=method,
                                        region_class=size,strategy=strategy,endpoint=endpoint,matching_setting=setting,
                                        eligible_pool_snvs=int(pool.sum()),dominant_locus=tops['locus'],
                                        dominant_ld_unit=tops['unit'],dominant_chromosome=tops['chrom'],
                                        contributing_loci=len(contributions['locus']),contributing_ld_units=len(contributions['unit']),
                                        dominant_locus_share=float(contributions['locus'].max()/observed) if observed>0 else np.nan,
                                        **info,**support,matching_readiness_pass=eligible_ready,
                                        rematched_p_remove_dominant_locus=remaining_info['p_raw_conditional'],
                                        rematched_remaining_observed=float(rematched[0,0]),
                                        rematched_background_status=remaining_info['background_balance_status'],
                                        rematched_calibration_status=remaining_info['calibration_status'],
                                        rematched_readiness_pass=removed_ready,
                                        rematched_movable_target_fraction=remaining_support['movable_target_fraction'],
                                        rematched_movable_statistic_fraction=remaining_support['movable_statistic_fraction'],
                                        null_distinct_statistic_values=len(np.unique(total[1:1+nref,0].round(12))),
                                        max_abs_mutation_fraction_difference=mutation_difference,
                                        joint_bin_histogram_fixed=True,
                                        spatial_p_raw=float(old_case.p_raw_conditional.iloc[0]),
                                        spatial_p_remove_dominant_locus=float(old_case.p_remove_dominant_locus.iloc[0]),
                                        spatial_technical_pass=bool(old_case.technical_diagnostics_pass.iloc[0]),
                                        biological_exchangeability_validated=False,
                                        claim='matched_conditional_annotation_diagnostic_not_causal_enrichment'))
        pd.DataFrame(rows).to_csv(out/'matched_tests.tsv',sep='\t',index=False,na_rep='')
        pd.DataFrame(unit_rows).to_csv(out/'unit_support.tsv.gz',sep='\t',index=False,na_rep='')
        bin_fields = ['case_id','unit_id','stratum_code','pool_snvs','target_snvs',
                      'unannotated_control_snvs','movable','cyclic_patterns','observed_mass',
                      'maf_min','maf_max','gc_min','gc_max','binding_min','binding_max']
        pd.DataFrame(bin_rows,columns=bin_fields).to_csv(
            out/'matching_strata.tsv.gz',sep='\t',index=False,na_rep='')
        np.savez_compressed(out/'null_draws.npz',**draws)
        receipt_path = folder/('SMOKE_COMPLETE.json' if args.k562_only else 'COMPLETE.json')
        dump(receipt_path,dict(program_index=int(program.program_index),human_program_id=program.human_program_id,
            signature=signature,source_receipt_sha256=sha(OLD/'shards'/f'p{program.program_index:04d}'/'COMPLETE.json'),
            attempt=attempt,tests=len(rows),k562_only=bool(args.k562_only),
            outputs={p.name:sha(p) for p in out.iterdir() if p.is_file()}))
        print('MATCHED_PROGRAM_COMPLETE',program.program_index,program.human_tf_symbols,len(rows),flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',type=Path,required=True)
    parser.add_argument('--shard',type=int,choices=range(32))
    parser.add_argument('--programs',type=int,nargs='+')
    parser.add_argument('--k562-only',action='store_true')
    args = parser.parse_args()
    if args.shard is None and not args.programs:
        parser.error('Provide --shard or --programs')
    main(args)
