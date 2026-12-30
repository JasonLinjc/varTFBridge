#!/usr/bin/env python3
"""Read-only design diagnostics; no outcomes, writes, fitting or resampling tests."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path('/__vartfbridge__/work/varTFBridge')
SOURCE = BASE / 'foodie_p1_calibration_readiness_20261021/results'
LD = BASE / 'foodie_genomewide_background_20261021/ld'
KEY = '21:34908600:T>C'
MOTIF = 'MA0625.3'
BINS = np.array([0, .001, .005, .01, .05, .1, .2, .5])


def measure(frame, target, group='unit_id'):
    """Group means then chromosome means, rather than SNP-wise iid summaries."""
    n = len(frame)
    result = dict(n=n, groups=int(frame[group].nunique()),
                  chromosomes=int(frame.chrom.nunique()))
    if not n:
        return dict(result, balance=False, design_gate=False)
    failures = []
    for field, scale, signed_limit, abs_limit in [
        ('binding', 1, .025, .05), ('gc_fraction', 1, .025, .05),
        ('maf', target['maf_width'], .25, .35),
    ]:
        delta = (frame[field] - target[field]) / scale
        signed = frame.assign(d=delta).groupby(['chrom', group]).d.mean().groupby('chrom').mean().mean()
        absolute = frame.assign(d=delta.abs()).groupby(['chrom', group]).d.mean().groupby('chrom').mean().mean()
        result[field] = dict(raw_signed=float(delta.mean()), raw_abs=float(delta.abs().mean()),
                             signed=float(signed), absolute=float(absolute),
                             min=float(frame[field].min()), median=float(frame[field].median()),
                             max=float(frame[field].max()))
        if abs(signed) > signed_limit + 1e-12:
            failures.append(field + '_signed')
        if absolute > abs_limit + 1e-12:
            failures.append(field + '_absolute')
    result.update(balance=not failures, failures=failures,
                  design_gate=n >= 20 and result['groups'] >= 15 and result['chromosomes'] >= 8 and not failures,
                  parent_coverage_gate=n >= 100 and result['groups'] >= 20 and result['chromosomes'] >= 10,
                  max_group_share=float(frame[group].value_counts().max() / n),
                  max_chromosome_share=float(frame.chrom.value_counts().max() / n),
                  known_low=int(frame.known_low.sum()), unknown=int(frame.unknown.sum()),
                  intermediate_qc_pass=int((frame.own_pip_status.eq('observed_qc_passed') & frame.own_pip.ge(.01) & frame.own_pip.lt(.1)).sum()),
                  bad_pip=int(frame.bad_pip.sum()), high_pip=int(frame.high.sum()),
                  wide=int(frame.wide.sum()), inside_selected_region=int(frame.inside_selected_region.sum()))
    return result


def deletion_checks(frame, target, column):
    rows = []
    for value in sorted(frame[column].unique()):
        m = measure(frame.loc[frame[column].ne(value)], target)
        rows.append(dict(removed=str(value), **m))
    return dict(total=len(rows), balance_pass=sum(x['balance'] for x in rows),
                design_pass=sum(x['design_gate'] for x in rows),
                min_n=min(x['n'] for x in rows), min_groups=min(x['groups'] for x in rows),
                min_chromosomes=min(x['chromosomes'] for x in rows),
                balance_failures=[dict(removed=x['removed'], failures=x['failures']) for x in rows if not x['balance']],
                worst_abs_signed={k: max(abs(x[k]['signed']) for x in rows) for k in ['binding', 'gc_fraction', 'maf']})


def ld_bound(frame, group):
    """Conservative seed-pair bounds, not selected-SNP exact pairwise LD."""
    pairs = []
    for chrom, g in frame.groupby('chrom'):
        label = str(chrom).removeprefix('chr')
        maxima = np.load(LD / ('chr' + label) / 'seed_pair_max_r2.npy')
        v = g.copy()
        v['seed'] = [(int(x.split(':')[1]) - 1) // 1000000 for x in v.control_variant_key]
        v = v[['seed', group]].drop_duplicates()
        assert not v.seed.duplicated().any()
        rows = list(v.itertuples(index=False, name=None))
        for i, (a, ua) in enumerate(rows):
            for b, ub in rows[i + 1:]:
                if ua != ub:
                    pairs.append(float(maxima[a, b]))
    threshold = .1 if group == 'unit_id' else .2
    assert all(x < threshold + 1e-6 for x in pairs)
    return dict(represented_cross_group_seed_pairs=len(pairs),
                max_seed_pair_r2_upper_bound=max(pairs) if pairs else None,
                seed_pairs_with_upper_bound_ge005=sum(x >= .05 for x in pairs),
                seed_pairs_with_upper_bound_ge01=sum(x >= .1 for x in pairs),
                exact_control_pair_LD_computed=False, cross_chromosome_LD_evaluated=False)


def main():
    summary = pd.read_csv(SOURCE / 'all_87_record_review.tsv', sep='\t')
    rows = summary.loc[summary.variant_key.eq(KEY) & summary.cell.eq('K562') & summary.trait.eq('RBCDW') & summary.selected_motif_id.eq(MOTIF)]
    assert len(rows) == 2 and set(rows.method) == {'FINEMAP', 'GCTB'}
    membership = pd.read_csv(SOURCE / 'audited_control_membership.tsv.gz', sep='\t')
    source = membership.loc[membership.target_variant_key.eq(KEY) & membership.target_cell.eq('K562') & membership.target_trait.eq('RBCDW') & membership.target_selected_motif_id.eq(MOTIF)]
    output = dict(target=KEY, rsid='rs73900579', cell='K562', motif=MOTIF,
                  trait='RBCDW', methods={}, overlap={}, outcomes_read=False,
                  formal_test_run=False, source_files_modified=False)
    sets = {}
    for r in rows.itertuples():
        f = source.loc[source.target_method.eq(r.method)].copy()
        assert len(f) == 84 and f.control_variant_key.is_unique
        assert f.loc[f.unknown, 'own_pip'].isna().all()
        assert not f.chrom.astype(str).str.removeprefix('chr').eq('21').any()
        index = min(int(np.searchsorted(BINS, r.target_maf, side='right') - 1), 6)
        target = dict(binding=r.target_binding, gc_fraction=r.target_gc_fraction,
                      maf=r.target_maf, maf_width=float(BINS[index + 1] - BINS[index]))
        u_wide = f.loc[~f.high & ~f.bad_pip]
        u = u_wide.loc[~u_wide.wide]
        low = u.loc[u.known_low]
        assert set(low.control_variant_key) <= set(u.control_variant_key) <= set(f.control_variant_key)
        assert low.own_pip.lt(.01).all() and low.own_pip_status.eq('observed_qc_passed').all()
        views = dict(original=f, original_low=f.loc[f.known_low],
                     U_keep_wide=u_wide, L_keep_wide=u_wide.loc[u_wide.known_low],
                     U=u, L=low, U_unknown=u.loc[u.unknown])
        data = dict(target=target, target_pip=float(r.target_own_pip), target_pip_status=r.target_own_pip_status,
                    views={name: measure(view, target) for name, view in views.items()}, sensitivity={})
        for name, view in [('U', u), ('L', low)]:
            data['sensitivity'][name] = dict(
                LOCO=deletion_checks(view, target, 'chrom'),
                LOGO=deletion_checks(view, target, 'unit_id'),
                r2_02_balance=measure(view, target, 'unit_r2_02'),
                primary_LD=ld_bound(view, 'unit_id'), sensitivity_LD=ld_bound(view, 'unit_r2_02'))
            sets[(r.method, name)] = set(view.control_variant_key)
        np.testing.assert_allclose(data['views']['U']['binding']['signed'], r.clean_binding_balanced_signed, atol=1e-12)
        assert len(u) == r.clean_n_controls
        output['methods'][r.method] = data
    for name in ['U', 'L']:
        a, b = sets[('FINEMAP', name)], sets[('GCTB', name)]
        output['overlap'][name] = dict(intersection=len(a & b), union=len(a | b),
                                      jaccard=len(a & b) / len(a | b),
                                      FINEMAP_only=len(a - b), GCTB_only=len(b - a))
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
