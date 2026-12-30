#!/usr/bin/env python3
"""Fixed outcome-blind continuous matching with chromosome-held-out validation."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp

from genomewide_background_common import PFMS, tracks
from integrate_nfat_chain_calibration import (
    BASE, KEY, MOTIF, digest, method_pool, pseudo_targets, read,
)
from run_motif_perturbation_pilot import load_pwms, score_batch, score_scalar

FIELDS = ['maf', 'gc_fraction', 'binding']
SCALES = np.array([.05, .10, .10])
BANDWIDTH = np.array([.015, .030, .030])


def select(pool, target):
    keep = (pool.chrom.ne('chr21') & pool.chrom.ne(target['chrom'])
            & pool.unit_id.ne(target['unit_id'])
            & pool.maf_bin.sub(target['maf_bin']).abs().le(1)
            & pool.gc_bin.sub(target['gc_bin']).abs().le(1))
    for field, caliper in zip(FIELDS, SCALES):
        keep &= pool[field].sub(target[field]).abs().le(caliper + 1e-12)
    return pool.loc[keep].copy()


def prior_weights(frame, delta):
    unit_n = frame.groupby('unit_id').control_variant_key.transform('size').to_numpy()
    per_chr = frame[['chrom', 'unit_id']].drop_duplicates().groupby('chrom').size()
    base = 1 / (frame.chrom.nunique() * frame.chrom.map(per_chr).to_numpy() * unit_n)
    logprior = np.log(base) - .5 * np.square(delta / BANDWIDTH).sum(axis=1)
    return logprior - logsumexp(logprior)


def fit_weights(frame, target):
    if frame.empty:
        return np.array([]), dict(solver_ok=False, solver_message='empty_pool', residual=None), np.array([])
    delta = frame[FIELDS].to_numpy(float) - np.array([target[x] for x in FIELDS])
    x = delta / SCALES
    lp = prior_weights(frame, delta)

    def objective(beta):
        logits = lp + x @ beta
        z = logsumexp(logits)
        weights = np.exp(logits - z)
        return z, weights @ x

    result = minimize(objective, np.zeros(3), jac=True, method='L-BFGS-B',
                      bounds=[(-20, 20)] * 3,
                      options=dict(maxiter=500, gtol=1e-9, ftol=1e-14))
    logits = lp + x @ result.x
    weights = np.exp(logits - logsumexp(logits))
    residual = float(np.max(np.abs(weights @ x)))
    info = dict(solver_ok=bool(result.success and residual <= 1e-6),
                solver_message=str(result.message), residual=residual,
                iterations=int(result.nit), dual_coefficients=result.x.tolist())
    return weights, info, np.exp(lp)


def balance(frame, target, weights):
    values, failures = {}, []
    for field, scale, signed_max, absolute_max in [
        ('maf', .05, .25, .35), ('gc_fraction', 1., .025, .05), ('binding', 1., .025, .05)
    ]:
        d = (frame[field].to_numpy() - target[field]) / scale
        signed, absolute = float(weights @ d), float(weights @ abs(d))
        values[field + '_signed'] = signed
        values[field + '_absolute'] = absolute
        if abs(signed) > signed_max + 1e-12:
            failures.append(field + '_signed')
        if absolute > absolute_max + 1e-12:
            failures.append(field + '_absolute')
    return dict(balance_pass=not failures, balance_failures=';'.join(failures), **values)


def evaluate(frame, target):
    n, groups, chroms = len(frame), int(frame.unit_id.nunique()), int(frame.chrom.nunique())
    base = dict(n=n, groups=groups, chromosomes=chroms,
                raw_parent_coverage=n >= 100 and groups >= 20 and chroms >= 10,
                raw_design_coverage=n >= 20 and groups >= 15 and chroms >= 8)
    w, info, prior = fit_weights(frame, target)
    if not n:
        return dict(**base, **info, balance_pass=False, balance_failures='empty_pool',
                    concentration_pass=False, readiness_pass=False), w
    np.testing.assert_allclose(w.sum(), 1., atol=1e-10)
    assert (w > 0).all() and np.isfinite(w).all()
    masses = frame.assign(weight=w)
    gw = masses.groupby('unit_id').weight.sum().to_numpy()
    cw = masses.groupby('chrom').weight.sum().to_numpy()
    snp_eff, group_eff, chr_eff = [float(1 / np.square(v).sum()) for v in (w, gw, cw)]
    concentration = bool(gw.max() <= .1 + 1e-12 and cw.max() <= .25 + 1e-12
                         and snp_eff >= 50 and group_eff >= 20 and chr_eff >= 10)
    b = balance(frame, target, w)
    unknown = frame.unknown.to_numpy()
    low = frame.known_low.to_numpy()
    result = dict(**base, **info, **b, concentration_pass=concentration,
                  snp_weight_dispersion_n=snp_eff, group_weight_dispersion_n=group_eff,
                  chromosome_weight_dispersion_n=chr_eff, max_group_mass=float(gw.max()),
                  max_chromosome_mass=float(cw.max()), max_snp_mass=float(w.max()),
                  known_low=int(low.sum()), unknown=int(unknown.sum()),
                  intermediate=int((~low & ~unknown).sum()),
                  known_low_mass=float(w @ low), unknown_mass=float(w @ unknown),
                  inside_selected_region_mass=float(w @ frame.inside_selected_region.to_numpy()),
                  prior_balance=balance(frame, target, prior),
                  unweighted_balance=balance(frame, target, np.full(n, 1 / n)),
                  membership_sha256=hashlib.sha256('\n'.join(sorted(frame.control_variant_key)).encode()).hexdigest())
    result['readiness_pass'] = bool(base['raw_parent_coverage'] and info['solver_ok'] and b['balance_pass'] and concentration)
    return result, w


def freeze_json(path, data):
    with path.open('x') as handle:
        json.dump(data, handle, indent=2, allow_nan=False)
        handle.write('\n')


def prepare_source(out):
    root = BASE / 'foodie_genomewide_background_20261021'
    old = BASE / 'foodie_nfat_integration_20261021/results'
    old_source = read(old / 'joint_accessible_source.tsv.gz')
    target_old = old_source.loc[old_source.control_variant_key.eq(KEY)].iloc[0]
    maf_bin, substitution = target_old.match_stratum.split('|')
    maf_bin, gc_bin = int(maf_bin), int(target_old.gc_bin)
    columns = ['variant_key', 'maf', 'match_stratum', 'finemap_pip', 'finemap_pip_status',
               'gctb_PIP', 'gctb_pip_status', 'known_raw_high_pip', 'inside_selected_region']
    parts = []
    for d in read(root / 'annotations/RBCDW/annotated_gwas.tsv.gz', usecols=columns, chunksize=100000):
        split = d.match_stratum.str.split('|', regex=False, expand=True)
        d['maf_bin'] = split[0].astype(int)
        parts.append(d.loc[split[1].eq(substitution) & d.maf_bin.sub(maf_bin).abs().le(2)])
    ann = pd.concat(parts, ignore_index=True)
    keys = set(ann.variant_key)
    pwm = load_pwms(PFMS, {MOTIF})[MOTIF]
    dnase, _ = tracks()
    frames, receipts, scalar_checks = [], {}, 0
    for chrom in range(1, 23):
        prep, ld = root / 'prepared' / f'chr{chrom}', root / 'ld' / f'chr{chrom}'
        for folder in [prep, ld]:
            receipts[str(folder / 'COMPLETE.json')] = digest(folder / 'COMPLETE.json')
        v = read(prep / 'variants.tsv.gz')
        v = v.loc[v.variant_key.isin(keys) & v.gc_bin.sub(gc_bin).abs().le(2) & v.K562_SNP_DNase].copy()
        if v.empty:
            continue
        sequences = np.load(prep / 'sequences.npy', mmap_mode='r')
        seq = sequences[v.index.to_numpy()].tolist()
        scored = np.vstack([score_batch(seq[i:i + 5000], v.alt.iloc[i:i + 5000].tolist(), pwm)
                            for i in range(0, len(v), 5000)])
        # Audit deterministic binding/center; no modulation endpoint or ranks.
        for i in sorted({0, len(v) // 2, len(v) - 1}):
            oracle = score_scalar(seq[i], v.alt.iloc[i], pwm)
            np.testing.assert_allclose(scored[i, [0, 1, 4]], oracle[[0, 1, 4]], atol=1e-10, rtol=0)
            scalar_checks += 1
        v['binding'] = np.maximum(scored[:, 0], scored[:, 1]) / pwm.max(axis=1).sum()
        v = v.loc[dnase['K562'].contains('chr' + str(chrom), v.pos0.to_numpy() + scored[:, 4])].copy()
        u = read(ld / 'variant_units.tsv.gz').set_index('variant_key')
        b = read(ld / 'blocks.tsv')
        b = b.loc[b.threshold.eq(.1)].set_index('unit_id')
        v['unit_id'] = v.variant_key.map(u['unit_r2_0.1'])
        v['unit_r2_02'] = v.variant_key.map(u['unit_r2_0.2'])
        v['block_Mb'] = v.unit_id.map((b.end - b.start) / 1e6)
        v['wide'] = v.block_Mb.gt(10)
        frames.append(v[['variant_key', 'chrom', 'gc_fraction', 'gc_bin', 'binding', 'unit_id',
                         'unit_r2_02', 'block_Mb', 'wide']])
        print('EXPANDED', chrom, len(v), flush=True)
    f = pd.concat(frames, ignore_index=True).merge(ann, on='variant_key', validate='one_to_one')
    assert f.unit_id.notna().all() and f.block_Mb.notna().all()
    saved = read(root / 'scores' / MOTIF / 'scored_pool.tsv.gz', usecols=['variant_key', 'binding_fraction']).set_index('variant_key')
    overlap = f.loc[f.variant_key.isin(saved.index)]
    np.testing.assert_allclose(overlap.binding, saved.loc[overlap.variant_key, 'binding_fraction'], atol=1e-10, rtol=0)
    f = f.rename(columns={'variant_key': 'control_variant_key'})
    exact = f.loc[f.maf_bin.eq(maf_bin) & f.gc_bin.eq(gc_bin)]
    assert set(exact.control_variant_key) == set(old_source.control_variant_key)
    f.to_csv(out / 'expanded_accessible_source.tsv.gz', sep='\t', index=False)
    freeze_json(out / 'source_audit.json', dict(expanded_source=len(f), old_exact_source=len(exact),
        cached_binding_checks=len(overlap), scalar_checks=scalar_checks,
        source_receipt_sha256=receipts, motif_sha256=digest(PFMS),
        annotation_receipt_sha256=digest(root / 'annotations/RBCDW/COMPLETE.json')))
    return f


def pool_for(frame, method, subset):
    pool = method_pool(frame.loc[frame.chrom.ne('chr21')], method, 'L' if subset == 'L' else 'U')
    return pool.loc[pool.unknown].copy() if subset == 'X' else pool


def flat(values):
    return {k: v for k, v in values.items() if not isinstance(v, (dict, list))}


def main(args):
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    previous = BASE / 'foodie_nfat_integration_20261021/results'
    source_hashes = {str(previous / f): digest(previous / f) for f in
                     ['COMPLETE.json', 'all_candidate_chains.evidence_v2.tsv.gz', 'target_background_membership.tsv.gz',
                      'pseudo_target_rematching.tsv', 'joint_accessible_source.tsv.gz']}
    f = prepare_source(out)
    target = f.loc[f.control_variant_key.eq(KEY)].iloc[0].to_dict()
    old_members = read(previous / 'target_background_membership.tsv.gz')
    old_pseudos = read(previous / 'pseudo_target_rematching.tsv')
    targets, rows, members, deletions, validations = {}, [], [], [], []
    for method in ['FINEMAP', 'GCTB']:
        for subset in ['U', 'L', 'X']:
            label = method + '_' + subset
            pool = pool_for(f, method, subset)
            controls = select(pool, target)
            stats, weights = evaluate(controls, target)
            stats['available_source_n'] = len(pool)
            targets[label] = stats
            rows.append(dict(comparison=label, **flat(stats)))
            members.append(controls.assign(comparison=label, weight=weights))
            if subset != 'X':
                old_keys = set(old_members.loc[old_members.comparison.eq(label), 'control_variant_key'])
                assert old_keys <= set(controls.control_variant_key), 'Expansion dropped old eligible control'
            # Refit weights for every target-level chromosome/group deletion.
            for column, mode in [('chrom', 'LOCO'), ('unit_id', 'LOGO')]:
                for value in sorted(controls[column].unique()):
                    m, _ = evaluate(controls.loc[controls[column].ne(value)], target)
                    deletions.append(dict(comparison=label, mode=mode, removed=value, **flat(m)))
            cohorts = {'expanded': pseudo_targets(controls)}
            if subset != 'X':
                keys = old_pseudos.loc[old_pseudos.comparison.eq(label), 'pseudo_key']
                cohort = pool.loc[pool.control_variant_key.isin(keys)]
                assert set(cohort.control_variant_key) == set(keys)
                cohorts['paired_previous'] = cohort
            for cohort_name, cohort in cohorts.items():
                for pseudo in cohort.to_dict('records'):
                    reference = select(pool, pseudo)
                    assert not reference.chrom.isin(['chr21', pseudo['chrom']]).any()
                    assert pseudo['unit_id'] not in set(reference.unit_id)
                    m, _ = evaluate(reference, pseudo)
                    validations.append(dict(comparison=label, cohort=cohort_name,
                        pseudo_key=pseudo['control_variant_key'], pseudo_chrom=pseudo['chrom'],
                        pseudo_unit=pseudo['unit_id'], pseudo_pip_status=pseudo['own_pip_status'],
                        pseudo_pip=pseudo['own_pip'], pseudo_inside_selected_region=pseudo['inside_selected_region'],
                        **flat(m)))
            print('MATCHED', label, len(controls), stats['readiness_pass'], flush=True)
    validation = pd.DataFrame(validations)
    chromosome_rows = []
    for (label, cohort, chrom), g in validation.groupby(['comparison', 'cohort', 'pseudo_chrom']):
        chromosome_rows.append(dict(comparison=label, cohort=cohort, chromosome=chrom, n=len(g),
                                   balance_pass=int(g.balance_pass.sum()), readiness_pass=int(g.readiness_pass.sum()),
                                   readiness_fraction=float(g.readiness_pass.mean())))
    validation_summary = []
    for label in targets:
        for cohort in ['expanded', 'paired_previous']:
            g = validation.loc[validation.comparison.eq(label) & validation.cohort.eq(cohort)]
            by_chr = [r for r in chromosome_rows if r['comparison'] == label and r['cohort'] == cohort]
            ready = bool(len(g) and g.readiness_pass.mean() >= .8 and len(by_chr) >= 10
                         and all(x['readiness_fraction'] >= .5 for x in by_chr))
            validation_summary.append(dict(comparison=label, cohort=cohort, n=len(g),
                chromosomes=len(by_chr), balance_pass=int(g.balance_pass.sum()),
                solver_pass=int(g.solver_ok.sum()), coverage_pass=int(g.raw_parent_coverage.sum()),
                concentration_pass=int(g.concentration_pass.sum()), readiness_pass=int(g.readiness_pass.sum()),
                validation_gate=ready))
            if cohort == 'expanded':
                targets[label]['validation_gate'] = ready
                targets[label]['overall_matching_readiness'] = bool(ready and targets[label]['readiness_pass'])
    pd.DataFrame(rows).to_csv(out / 'target_matching_summary.tsv', sep='\t', index=False)
    pd.concat(members, ignore_index=True).to_csv(out / 'target_weighted_membership.tsv.gz', sep='\t', index=False)
    validation.to_csv(out / 'heldout_validation.tsv.gz', sep='\t', index=False)
    pd.DataFrame(validation_summary).to_csv(out / 'validation_summary.tsv', sep='\t', index=False)
    pd.DataFrame(chromosome_rows).to_csv(out / 'heldout_chromosome_summary.tsv', sep='\t', index=False)
    pd.DataFrame(deletions).to_csv(out / 'target_deletion_sensitivity.tsv.gz', sep='\t', index=False)
    # Append a versioned supplemental status, leaving prior NFATC3/NFATC2 chains intact.
    targeted = read(previous / 'rs73900579_NFAT_RUNX1.chains.tsv')
    targeted['continuous_matching_version'] = 'fixed_v1_adjacent_bins_entropy_tilt'
    targeted['continuous_matching_status'] = 'not_tested_for_competing_NFATC2'
    selected = targeted.human_tf_symbols.eq('NFATC3')
    targeted.loc[selected, 'continuous_matching_status'] = 'matching_diagnostics_completed_formal_calibration_not_run'
    targeted['continuous_matching_results'] = ''
    targeted.loc[selected, 'continuous_matching_results'] = json.dumps({k: dict(n=v['n'], readiness=v['overall_matching_readiness']) for k, v in targets.items()})
    targeted.to_csv(out / 'rs73900579_NFAT_RUNX1.continuous_matching.tsv', sep='\t', index=False)
    assert all(digest(path) == value for path, value in source_hashes.items())
    receipt = dict(lifecycle='completed_continuous_matching_and_heldout_diagnostics',
        formal_calibration_run=False, target_tail_pvalues_computed=False, unknown_pip_imputed=False,
        source_results_modified=False, source_hashes=source_hashes, target=KEY, motif=MOTIF,
        targets=targets, validation_summary=validation_summary,
        outputs_sha256={p.name: digest(p) for p in out.iterdir() if p.is_file()})
    freeze_json(out / 'COMPLETE.json', receipt)
    print(json.dumps({'targets': {k: dict(n=v['n'], ready=v['overall_matching_readiness']) for k, v in targets.items()},
                      'validation': validation_summary}, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    main(parser.parse_args())
