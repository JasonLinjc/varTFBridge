#!/usr/bin/env python3
"""Capped minimum-distance matching and separate low-PIP supply audit."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linprog

from integrate_nfat_chain_calibration import BASE, KEY, MOTIF, digest, method_pool, read
from run_nfat_continuous_matching import FIELDS, SCALES, freeze_json, pool_for, select

PREVIOUS = BASE / 'foodie_nfat_continuous_matching_20261021/results'
TOL = 1e-7


def fit_capped(frame, target, snp_cap=.01):
    """Return no substitute weights if the frozen constrained problem fails."""
    f = frame.sort_values('control_variant_key').copy()
    n, groups, chromosomes = len(f), int(f.unit_id.nunique()), int(f.chrom.nunique())
    stats = dict(eligible_n=n, eligible_groups=groups, eligible_chromosomes=chromosomes,
                 snp_cap=snp_cap, group_cap=.05, chromosome_cap=.1,
                 solver_ok=False, matching_pass=False, primary_readiness_pass=False,
                 support_n=None, support_groups=None, support_chromosomes=None,
                 max_snp_mass=None, max_group_mass=None, max_chromosome_mass=None,
                 snp_weight_dispersion_n=None, group_weight_dispersion_n=None,
                 chromosome_weight_dispersion_n=None, max_constraint_violation=None,
                 known_low_n=int(f.known_low.sum()) if 'known_low' in f else 0,
                 unknown_n=int(f.unknown.sum()) if 'unknown' in f else 0)
    if n * snp_cap < 1 - TOL or groups * .05 < 1 - TOL or chromosomes * .1 < 1 - TOL:
        stats.update(failure='insufficient_capacity_before_optimization', solver_status=None)
        return stats, f.assign(weight=np.nan)
    x = (f[FIELDS].to_numpy(float) - np.array([target[k] for k in FIELDS])) / SCALES
    g = pd.get_dummies(f.unit_id).to_numpy(float).T
    c = pd.get_dummies(f.chrom).to_numpy(float).T
    upper = np.vstack([abs(x).T, g, c])
    bounds = np.r_[.35, .5, .5, np.full(len(g), .05), np.full(len(c), .1)]
    eq = np.vstack([np.ones(n), x.T])
    rhs = np.array([1., 0., 0., 0.])
    tie = np.array([int(hashlib.sha256(k.encode()).hexdigest()[:12], 16) / 16**12
                    for k in f.control_variant_key])
    cost = np.square(x).sum(axis=1) + 1e-9 * tie
    result = linprog(cost, A_ub=upper, b_ub=bounds, A_eq=eq, b_eq=rhs,
                     bounds=[(0, snp_cap)] * n, method='highs',
                     options=dict(primal_feasibility_tolerance=1e-9,
                                  dual_feasibility_tolerance=1e-9))
    stats.update(solver_status=int(result.status), solver_message=str(result.message))
    if not result.success:
        stats['failure'] = 'infeasible_covariate_or_capacity_constraints' if result.status == 2 else 'numerical_solver_failure'
        return stats, f.assign(weight=np.nan)
    w = result.x
    violation = float(max(np.max(abs(eq @ w - rhs)), np.max(upper @ w - bounds),
                          -w.min(), w.max() - snp_cap, 0))
    stats['max_constraint_violation'] = violation
    if violation > TOL or not np.isfinite(w).all():
        stats['failure'] = 'postfit_constraint_verification_failed'
        return stats, f.assign(weight=np.nan)
    active = w > 1e-10
    gw, cw = g @ w, c @ w
    stats.update(solver_ok=True, matching_pass=True, failure='',
                 support_n=int(active.sum()), support_groups=int(f.loc[active].unit_id.nunique()),
                 support_chromosomes=int(f.loc[active].chrom.nunique()),
                 max_snp_mass=float(w.max()), max_group_mass=float(gw.max()), max_chromosome_mass=float(cw.max()),
                 snp_weight_dispersion_n=float(1 / (w @ w)),
                 group_weight_dispersion_n=float(1 / (gw @ gw)),
                 chromosome_weight_dispersion_n=float(1 / (cw @ cw)),
                 maf_signed=float(w @ x[:, 0]), maf_absolute=float(w @ abs(x[:, 0])),
                 gc_signed=float(w @ x[:, 1] * .1), gc_absolute=float(w @ abs(x[:, 1]) * .1),
                 binding_signed=float(w @ x[:, 2] * .1), binding_absolute=float(w @ abs(x[:, 2]) * .1),
                 unknown_mass=float(w @ f.unknown.to_numpy()),
                 known_low_mass=float(w @ f.known_low.to_numpy()),
                 inside_selected_region_mass=float(w @ f.inside_selected_region.to_numpy()),
                 objective=float(cost @ w))
    stats['primary_readiness_pass'] = bool(snp_cap == .01 and stats['support_n'] >= 100
                                          and stats['support_groups'] >= 20 and stats['support_chromosomes'] >= 10)
    return stats, f.assign(weight=w)


def size(frame):
    return dict(n=len(frame), groups=int(frame.unit_id.nunique()), chromosomes=int(frame.chrom.nunique()))


def low_pip_audit(source, target, out):
    stages, statuses, scenarios, members = [], [], [], []
    for method in ['FINEMAP', 'GCTB']:
        prefix, col = ('finemap', 'finemap_pip') if method == 'FINEMAP' else ('gctb', 'gctb_PIP')
        f = source.copy()
        stages.append(dict(method=method, stage='00_prepared_joint_accessible_source', **size(f)))
        conditions = [
            ('01_own_QC_pass_PIP_lt001', lambda d: d[prefix + '_pip_status'].eq('observed_qc_passed') & d[col].lt(.01)),
            ('02_exclude_any_raw_high_PIP', lambda d: ~d.known_raw_high_pip),
            ('03_exclude_chr21', lambda d: d.chrom.ne('chr21')),
            ('04_exclude_wide_LD', lambda d: ~d.wide),
            ('05_adjacent_MAF_GC_bins', lambda d: d.maf_bin.sub(target['maf_bin']).abs().le(1) & d.gc_bin.sub(target['gc_bin']).abs().le(1)),
            ('06_MAF_caliper', lambda d: d.maf.sub(target['maf']).abs().le(.05 + 1e-12)),
            ('07_GC_caliper', lambda d: d.gc_fraction.sub(target['gc_fraction']).abs().le(.1 + 1e-12)),
            ('08_binding_caliper', lambda d: d.binding.sub(target['binding']).abs().le(.1 + 1e-12)),
        ]
        for stage, condition in conditions:
            f = f.loc[condition(f)].copy()
            stages.append(dict(method=method, stage=stage, **size(f)))
        expected = select(pool_for(source, method, 'L'), target)
        assert set(f.control_variant_key) == set(expected.control_variant_key)
        near = select(source.loc[~source.wide], target)
        for (status, region), g in near.groupby([prefix + '_pip_status', 'inside_selected_region']):
            statuses.append(dict(method=method, own_pip_status=status, inside_selected_region=bool(region),
                                 **size(g), known_other_method_low=int((g['gctb_PIP' if method == 'FINEMAP' else 'finemap_pip'].lt(.01)
                                    & g['gctb_pip_status' if method == 'FINEMAP' else 'finemap_pip_status'].eq('observed_qc_passed')).sum())))
        base = method_pool(source.loc[source.chrom.ne('chr21')], method, 'L', keep_wide=True)
        primary_keys = set(expected.control_variant_key)
        definitions = [
            ('primary', False, 1, 1, .05, .10, .10),
            ('keep_wide_sensitivity', True, 1, 1, .05, .10, .10),
            ('wider_GC_sensitivity', False, 1, 2, .05, .15, .10),
            ('wider_MAF_sensitivity', False, 2, 1, .07, .10, .10),
            ('wider_binding_sensitivity', False, 1, 1, .05, .10, .15),
            ('wider_MAF_GC_sensitivity', False, 2, 2, .07, .15, .10),
        ]
        for name, wide, mb, gb, maf, gc, binding in definitions:
            keep = (base.maf_bin.sub(target['maf_bin']).abs().le(mb)
                    & base.gc_bin.sub(target['gc_bin']).abs().le(gb)
                    & base.maf.sub(target['maf']).abs().le(maf + 1e-12)
                    & base.gc_fraction.sub(target['gc_fraction']).abs().le(gc + 1e-12)
                    & base.binding.sub(target['binding']).abs().le(binding + 1e-12))
            if not wide:
                keep &= ~base.wide
            candidate = base.loc[keep].copy()
            assert candidate.known_low.all() and not candidate.unknown.any()
            assert not candidate.chrom.eq('chr21').any()
            for cap in [.01, .02]:
                m, weighted = fit_capped(candidate, target, cap)
                scenarios.append(dict(method=method, scenario=name, audit_only=True,
                    new_keys=len(set(candidate.control_variant_key) - primary_keys),
                    new_groups=len(set(candidate.unit_id) - set(expected.unit_id)),
                    includes_wide_groups=bool(candidate.wide.any()), **m))
                if cap == .01:
                    members.append(weighted.assign(method=method, scenario=name, audit_only=True,
                        new_to_primary=~weighted.control_variant_key.isin(primary_keys)))
    pd.DataFrame(stages).to_csv(out / 'low_pip_attrition.tsv', sep='\t', index=False)
    pd.DataFrame(statuses).to_csv(out / 'near_target_pip_status.tsv', sep='\t', index=False)
    pd.DataFrame(scenarios).to_csv(out / 'low_pip_supplementation_scenarios.tsv', sep='\t', index=False)
    pd.concat(members, ignore_index=True).to_csv(out / 'low_pip_sensitivity_membership.tsv.gz', sep='\t', index=False)
    return scenarios


def main(args):
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    files = ['COMPLETE.json', 'expanded_accessible_source.tsv.gz', 'heldout_validation.tsv.gz',
             'target_weighted_membership.tsv.gz', 'rs73900579_NFAT_RUNX1.continuous_matching.tsv']
    input_hashes = {str(PREVIOUS / name): digest(PREVIOUS / name) for name in files}
    prior = __import__('json').loads((PREVIOUS / 'COMPLETE.json').read_text())
    for name in files[1:]:
        assert digest(PREVIOUS / name) == prior['outputs_sha256'][name]
    source = read(PREVIOUS / 'expanded_accessible_source.tsv.gz')
    target = source.loc[source.control_variant_key.eq(KEY)].iloc[0].to_dict()
    old_valid = read(PREVIOUS / 'heldout_validation.tsv.gz')
    old_members = read(PREVIOUS / 'target_weighted_membership.tsv.gz')
    targets, target_rows, memberships, validations, deletion = {}, [], [], [], []
    for method in ['FINEMAP', 'GCTB']:
        for subset in ['U', 'L', 'X']:
            label = method + '_' + subset
            pool = pool_for(source, method, subset)
            controls = select(pool, target)
            assert set(controls.control_variant_key) == set(old_members.loc[old_members.comparison.eq(label), 'control_variant_key'])
            for cap in [.01, .02]:
                m, weighted = fit_capped(controls, target, cap)
                target_rows.append(dict(comparison=label, profile='primary' if cap == .01 else 'design_only_50', **m))
                if cap == .01:
                    targets[label] = m
                memberships.append(weighted.assign(comparison=label, profile='primary' if cap == .01 else 'design_only_50'))
            for column, mode in [('chrom', 'LOCO'), ('unit_id', 'LOGO')]:
                for value in sorted(controls[column].unique()):
                    m, _ = fit_capped(controls.loc[controls[column].ne(value)], target)
                    deletion.append(dict(comparison=label, mode=mode, removed=value, **m))
            for r in old_valid.loc[old_valid.comparison.eq(label)].itertuples():
                pseudo = pool.loc[pool.control_variant_key.eq(r.pseudo_key)].iloc[0].to_dict()
                reference = select(pool, pseudo)
                assert not reference.chrom.isin(['chr21', pseudo['chrom']]).any()
                m, _ = fit_capped(reference, pseudo)
                validations.append(dict(comparison=label, cohort=r.cohort,
                    evaluation_type='repeated_development_not_independent_confirmation',
                    pseudo_key=r.pseudo_key, pseudo_chrom=pseudo['chrom'], pseudo_unit=pseudo['unit_id'],
                    pseudo_pip_status=pseudo['own_pip_status'], pseudo_pip=pseudo['own_pip'], **m))
            print('CAPPED', label, targets[label]['matching_pass'], flush=True)
    v = pd.DataFrame(validations)
    assert len(v) == len(old_valid)
    chrom_rows, summary = [], []
    for (label, cohort, chrom), g in v.groupby(['comparison', 'cohort', 'pseudo_chrom']):
        chrom_rows.append(dict(comparison=label, cohort=cohort, chromosome=chrom, n=len(g),
            passed=int(g.primary_readiness_pass.sum()), pass_fraction=float(g.primary_readiness_pass.mean())))
    for label in targets:
        for cohort in ['expanded', 'paired_previous']:
            g = v.loc[v.comparison.eq(label) & v.cohort.eq(cohort)]
            ch = [r for r in chrom_rows if r['comparison'] == label and r['cohort'] == cohort]
            passed = bool(len(g) and g.primary_readiness_pass.mean() >= .8 and len(ch) >= 10
                          and all(r['pass_fraction'] >= .5 for r in ch))
            summary.append(dict(comparison=label, cohort=cohort, n=len(g), chromosomes=len(ch),
                matching_pass=int(g.matching_pass.sum()), passed=int(g.primary_readiness_pass.sum()),
                pass_fraction=float(g.primary_readiness_pass.mean()) if len(g) else None,
                validation_gate=passed, capacity_failures=int(g.failure.eq('insufficient_capacity_before_optimization').sum()),
                feasibility_failures=int(g.failure.eq('infeasible_covariate_or_capacity_constraints').sum())))
            if cohort == 'expanded':
                targets[label]['validation_gate'] = passed
                targets[label]['operational_matching_readiness'] = bool(passed and targets[label]['primary_readiness_pass'])
    pd.DataFrame(target_rows).to_csv(out / 'target_capped_summary.tsv', sep='\t', index=False)
    pd.concat(memberships, ignore_index=True).to_csv(out / 'target_capped_membership.tsv.gz', sep='\t', index=False)
    v.to_csv(out / 'heldout_capped_validation.tsv.gz', sep='\t', index=False)
    pd.DataFrame(summary).to_csv(out / 'validation_summary.tsv', sep='\t', index=False)
    pd.DataFrame(chrom_rows).to_csv(out / 'heldout_chromosome_summary.tsv', sep='\t', index=False)
    pd.DataFrame(deletion).to_csv(out / 'target_deletion_sensitivity.tsv.gz', sep='\t', index=False)
    scenarios = low_pip_audit(source, target, out)
    chain = read(PREVIOUS / 'rs73900579_NFAT_RUNX1.continuous_matching.tsv')
    old_columns = chain.copy()
    chain['capped_matching_version'] = 'v2_minimum_distance_caps_001_005_010'
    chain['capped_matching_status'] = 'not_tested_for_competing_NFATC2'
    chain.loc[chain.human_tf_symbols.eq('NFATC3'), 'capped_matching_status'] = 'development_matching_evaluated_not_formally_calibrated'
    chain['capped_matching_results'] = ''
    import json
    chain.loc[chain.human_tf_symbols.eq('NFATC3'), 'capped_matching_results'] = json.dumps(targets, sort_keys=True)
    pd.testing.assert_frame_equal(chain[old_columns.columns], old_columns)
    chain.to_csv(out / 'rs73900579_NFAT_RUNX1.capped_matching.tsv', sep='\t', index=False)
    assert all(digest(path) == value for path, value in input_hashes.items())
    receipt = dict(lifecycle='completed_capped_matching_and_low_PIP_supply_audit',
        target=KEY, motif=MOTIF, inputs_sha256=input_hashes, targets=targets, validation_summary=summary,
        sensitivity_scenarios=scenarios, formal_calibration=False, independent_confirmation=False,
        unknown_pip_imputed=False, source_results_modified=False,
        outputs_sha256={p.name: digest(p) for p in out.iterdir() if p.is_file()})
    freeze_json(out / 'COMPLETE.json', receipt)
    print(json.dumps({'targets': targets, 'validation': summary}, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    main(parser.parse_args())
