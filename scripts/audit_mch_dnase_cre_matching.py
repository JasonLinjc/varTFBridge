#!/usr/bin/env python3
"""Check frozen baseline reproduction, DNase calipers and LD-unique allocation."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from assess_mch_cre_ld_feasibility import BASE, read, save, sha, write_json


def audit(root, out):
    out.mkdir(parents=True, exist_ok=False)
    receipt = json.loads((root/'COMPLETE.json').read_text())
    for name, expected in receipt['outputs'].items():
        assert sha(root/name) == expected
    previous = BASE/'mch_cre_ld_feasibility_20261102/noncoding/results'
    result = read(root/'cre_matching_feasibility.tsv.gz', dtype={'ld_threshold': str})
    old = read(previous/'network_feasibility.tsv.gz', dtype={'ld_threshold': str})
    keys = ['program_id', 'method', 'ld_threshold', 'matching']
    old = old.loc[old.unit.eq('CRE')].set_index(keys)
    baseline = result.loc[result.signal_matching.eq('previous_no_signal') &
                          result.control_exclusion.eq('distinct_ld')].set_index(keys)
    assert baseline.index.is_unique and len(baseline) == len(old) == 2256
    old = old.loc[baseline.index]
    for new_name, old_name in [('target_cres', 'target_units'), ('target_ld', 'target_ld'),
        ('endpoint_mass', 'endpoint_mass'), ('endpoint_snvs', 'endpoint_snvs'),
        ('target_fraction_5ld', 'target_fraction_5ld'), ('mass_fraction_5ld', 'mass_fraction_5ld'),
        ('allocated_pairs', 'allocated_pairs_distinct_ld'),
        ('allocated_mass_fraction', 'allocated_mass_fraction'),
        ('structural_max_smd', 'max_abs_smd_allocated_subset')]:
        np.testing.assert_allclose(baseline[new_name], old[old_name], atol=1e-10, rtol=1e-10, equal_nan=True)
    np.testing.assert_array_equal(baseline.previous_screen_pass, old.screen_pass)
    pairs = read(root/'cre_allocated_pairs.tsv.gz', dtype={'ld_threshold': str})
    counts = read(root/'cre_target_control_counts.tsv.gz', dtype={'ld_threshold': str})
    group = keys+['signal_matching', 'control_exclusion']
    assert not pairs.duplicated(group+['target_ld']).any()
    assert not pairs.duplicated(group+['control_ld']).any()
    assert pairs.target_ld.ne(pairs.control_ld).all()
    cross = pairs.control_exclusion.eq('pair_crosschromosome')
    assert pairs.loc[cross, 'target_chrom'].ne(pairs.loc[cross, 'control_chrom']).all()
    signal = read(root/'cre_signal_inventory.tsv.gz').set_index('unit_id')
    for (method, threshold), subset in pairs.groupby(['method', 'ld_threshold']):
        table = read(previous/f'{method}_r2{threshold}_CRE_units.tsv.gz').set_index('unit_id')
        target = table.loc[subset.target].reset_index(drop=True)
        control = table.loc[subset.control].reset_index(drop=True)
        assert (target.promoter.to_numpy() == control.promoter.to_numpy()).all()
        for col in ['length', 'n_snps', 'n_genes', 'n_fp']:
            assert (np.abs(np.log2(target[col].to_numpy()/control[col].to_numpy())) <= 1+1e-12).all()
        for col, caliper in [('gc', .05), ('maf', .05), ('coverage', .20), ('re2g_max', .20), ('gene_logexpr', 1.)]:
            applicable = np.ones(len(subset), bool) if col in ['gc', 'maf', 'coverage'] else subset.matching.eq('link_context').to_numpy()
            assert (np.abs(target[col].to_numpy()-control[col].to_numpy())[applicable] <= caliper+1e-12).all()
        ts, cs = signal.loc[subset.target].reset_index(drop=True), signal.loc[subset.control].reset_index(drop=True)
        quantitative = subset.signal_matching.ne('previous_no_signal').to_numpy()
        assert ts.dnase_eligible.to_numpy()[quantitative].all() and cs.dnase_eligible.to_numpy()[quantitative].all()
        for rep in [1, 2]:
            applicable = quantitative if rep == 1 else subset.signal_matching.eq('both_replicates').to_numpy()
            for suffix, caliper in [('log', .5), ('coverage', .05)]:
                col = f'dnase_rep{rep}_{suffix}'
                assert (np.abs(ts[col].to_numpy()-cs[col].to_numpy())[applicable] <= caliper+1e-12).all()
        local_counts = counts.loc[counts.method.eq(method) & counts.ld_threshold.eq(threshold)]
        target_lds = {key: set(table.loc[g.target, 'ld']) for key, g in local_counts.groupby(group)}
        for key, g in subset.groupby(group):
            assert not set(g.control_ld) & target_lds[key]
    # Missing quantitative signal must remain unsupported, not disappear from denominator.
    quantitative = counts.signal_matching.ne('previous_no_signal')
    assert counts.loc[quantitative & ~counts.dnase_eligible, 'controls'].eq(0).all()
    for col in ['target_cres', 'target_ld', 'endpoint_snvs', 'endpoint_mass']:
        assert result.groupby(keys)[col].nunique(dropna=False).le(1).all()
    stable_keys = ['program_id', 'program', 'method', 'matching', 'signal_matching', 'control_exclusion']
    stable = result.groupby(stable_keys).agg(ld_settings=('ld_threshold', 'nunique'),
        both_ld_pass=('diagnostic_screen_pass', 'all'),
        max_diagnostic_smd=('diagnostic_max_smd', 'max'),
        min_target_coverage=('target_fraction_5ld', 'min'),
        min_mass_coverage=('mass_fraction_5ld', 'min'),
        min_allocated_mass_fraction=('allocated_mass_fraction', 'min'),
        max_endpoint_mass=('endpoint_mass', 'max'),
        max_dominant_ld_share=('dominant_ld_mass_share', 'max')).reset_index()
    save(stable, out/'cre_stability_across_ld.tsv')
    save(stable.loc[stable.both_ld_pass], out/'cre_stable_diagnostic_pass.tsv')
    write_json(out/'audit.json', dict(source_hashes_verified=True, frozen_baseline_rows_reproduced=len(baseline),
        selected_pair_rows_checked=len(pairs), ld_exclusions_and_calipers_passed=True,
        quantitative_missing_targets_retained=True,
        interpretation='Diagnostic feasibility only, neither genetic enrichment nor causal exchangeability established.'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    audit(args.root, args.out)
