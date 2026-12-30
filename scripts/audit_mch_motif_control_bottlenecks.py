#!/usr/bin/env python3
"""Audit diagnostic partitions, monotonicity, membership and source preservation."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from assess_mch_cre_ld_feasibility import read, save, sha, write_json


def main(root, out):
    out.mkdir(parents=True, exist_ok=False)
    receipt = json.loads((root/'COMPLETE.json').read_text())
    for name, expected in receipt['outputs'].items(): assert sha(root/name) == expected
    provenance = json.loads((root/'summary.json').read_text())
    for path, digest in provenance['inputs'].items(): assert sha(path) == digest
    opts = {'dtype': {'ld_threshold': str}}
    cases = ['program', 'method', 'target', 'rsid', 'ld_threshold', 'domain', 'exclusion']
    f = read(root/'factorial_counts.tsv', **opts)
    assert len(f) == 6144 and not f.duplicated(cases+['pool', 'subset_bits']).any()
    comparisons = 0
    for key, g in f.groupby(cases+['pool']):
        indexed = g.set_index('subset_bits')
        assert set(indexed.index) == set(range(32))
        for bits in range(32):
            for bit in range(5):
                if bits & (1 << bit): continue
                narrower = indexed.loc[bits | (1 << bit), ['snps', 'ld_groups', 'chromosomes']].to_numpy(int)
                broader = indexed.loc[bits, ['snps', 'ld_groups', 'chromosomes']].to_numpy(int)
                assert (narrower <= broader).all()
                comparisons += 1
    for key, g in f.groupby(cases+['subset_bits']):
        d = g.set_index('pool')
        assert d.loc['all_reference_qc', 'snps'] == d.loc[['qc_observed', 'unmeasured_or_unmatched', 'measured_qc_failed_or_invalid'], 'snps'].sum()
        assert d.loc['qc_observed', 'snps'] == d.loc[['qc_low_pip_le001', 'qc_above001'], 'snps'].sum()
    ceiling = read(root/'coverage_ceiling.tsv', **opts)
    detail = read(root/'fully_matched_status_detail.tsv.gz', **opts)
    detail_groups = {key: g for key, g in detail.groupby(cases)}
    for row in ceiling.itertuples():
        key = tuple(getattr(row, k) for k in cases)
        g = detail_groups.get(key, detail.iloc[:0])
        assert len(g) == row.all_reference_qc_snps
        assert g.control_ld.nunique() == row.all_reference_qc_ld_groups
        unknown = g.source_status.eq('not_assessed_or_unmatched')
        low = g.source_status.eq('observed_qc_passed') & g.raw_pip.le(.01)
        assert g.loc[unknown, 'raw_pip'].isna().all()
        assert g.loc[unknown | low, 'control_ld'].nunique() == row.unknown_measured_low_pip_upper_bound_ld
        assert (unknown | low).sum() == row.unknown_measured_low_pip_upper_bound_snps
        assert row.qc_low_pip_le001_ld_groups <= row.unknown_measured_low_pip_upper_bound_ld <= row.all_reference_qc_ld_groups
    previous = read(root/'previous_result_reproduction.tsv', **opts)
    assert len(previous) == 64 and previous.reproduced.all()
    nearest = read(root/'nearest_ld_diagnostics.tsv.gz', **opts)
    for key, g in nearest.groupby(cases+['pool']):
        assert not g.control_ld.duplicated().any() and len(g) <= 20
        assert np.all(np.diff(g.sort_values('rank').minimax_factor) >= -1e-12)
        expected = np.maximum.reduce([g.maf_difference/.02, g.gc51_difference/(2/51), g.binding_difference/.1])
        np.testing.assert_allclose(g.minimax_factor, expected, atol=1e-10)
        if key[-1] == 'qc_low_pip_le001':
            assert g.source_status.eq('observed_qc_passed').all() and g.raw_pip.le(.01).all()
        if key[-1] == 'unmeasured_or_unmatched':
            assert g.raw_pip.isna().all()
    radii = read(root/'required_matching_radii.tsv', **opts)
    assert not radii.threshold_changed.any()
    for key, g in radii.groupby(cases+['pool', 'varying']):
        d = g.set_index('required_ld')
        assert set(d.index) == {5, 20}
        assert (d.available_ld < d.index).equals(d.required_radius.isna())
        if d.required_radius.notna().all(): assert d.required_radius.loc[5] <= d.required_radius.loc[20]
    def primary(d):
        return d.loc[d.ld_threshold.eq('0.1') & d.exclusion.eq('cross_chromosome')]
    save(primary(ceiling), out/'primary_coverage_ceiling.tsv')
    ablations = read(root/'constraint_ablations.tsv', **opts)
    save(primary(ablations).loc[lambda x: ~x.omitted.fillna('').str.contains(';')], out/'primary_single_condition_removal.tsv')
    save(primary(radii), out/'primary_required_radii.tsv')
    save(primary(detail), out/'primary_full_match_status.tsv')
    save(primary(read(root/'funnel.tsv', **opts)), out/'primary_funnel.tsv')
    save(primary(f).loc[lambda x: x.subset_bits.isin([0, 16, 19, 23, 27, 31])], out/'primary_binding_interactions.tsv')
    write_json(out/'audit.json', dict(source_hashes_verified=True, prior_rows_reproduced=64,
        factorial_rows_checked=len(f), monotonicity_checks=comparisons,
        partition_checks_passed=True, unknown_pip_preserved_missing=True,
        unknown_upper_bound_is_not_imputation=True, nearest_ld_uniqueness_checked=True,
        thresholds_changed=False, calibrated_pvalues_issued=False))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    main(args.root, args.out)
