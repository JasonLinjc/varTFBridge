#!/usr/bin/env python3
"""Audit recovered MCH collection and summarize prespecified readiness gates."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def main(root):
    result_dir = root / 'results'
    receipt = json.loads((result_dir / 'COMPLETE.json').read_text())
    for name, value in receipt['outputs'].items():
        assert digest(result_dir / name) == value, name
    data = pd.read_csv(result_dir / 'matched_spatial_comparison.tsv.gz', sep='\t',
                       keep_default_na=False, na_values=[''])
    assert len(data) == 42912
    for col in ['matching_readiness_pass', 'rematched_readiness_pass',
                'technical_diagnostics_pass', 'distributed_matched_conditional_diagnostic']:
        assert pd.api.types.is_bool_dtype(data[col]), col
    balance = (data.observed_hit_snvs.ge(20) & data.hit_count_ratio.between(.5, 2)
               & data[['maf_abs_smd', 'gc_abs_smd', 'binding_abs_smd']].le(.2).all(axis=1))
    technical = balance & data.calibration_status.eq('internal_mc_pass')
    np.testing.assert_array_equal(technical, data.technical_diagnostics_pass)
    ready = technical & data.movable_target_fraction.ge(.8) & data.movable_statistic_fraction.ge(.8)
    np.testing.assert_array_equal(ready, data.matching_readiness_pass)
    rematched = (data.rematched_background_status.eq('diagnostic_balance_pass')
                 & data.rematched_calibration_status.eq('internal_mc_pass')
                 & data.rematched_movable_target_fraction.ge(.8)
                 & data.rematched_movable_statistic_fraction.ge(.8))
    np.testing.assert_array_equal(rematched, data.rematched_readiness_pass)
    # Independent BH implementation; retain full planned family sizes.
    for _, group in data.groupby(['cell_role', 'region_class', 'strategy', 'matching_setting']):
        p = group.p_raw_conditional.where(group.matching_readiness_pass, 1.)
        ranked = p.sort_values(kind='stable')
        adjusted = ranked * len(p) / np.arange(1, len(p) + 1)
        adjusted = adjusted.iloc[::-1].cummin().iloc[::-1].clip(upper=1).reindex(group.index)
        adjusted = adjusted.where(group.matching_readiness_pass)
        np.testing.assert_allclose(adjusted, group.q_role_family_diagnostic, equal_nan=True)
    distributed = (ready & data.q_role_family_diagnostic.le(.05) & rematched
                   & data.rematched_p_remove_dominant_locus.le(.05)
                   & data.contributing_loci.ge(3) & data.dominant_locus_share.le(.5))
    np.testing.assert_array_equal(distributed, data.distributed_matched_conditional_diagnostic)
    # No undefined dominance for positive mass; no missing value converted into zero.
    assert data.loc[data.observed.gt(0), 'dominant_locus_share'].notna().all()
    assert data.loc[data.observed.eq(0), 'dominant_locus_share'].isna().all()
    old = root.parent
    preserved = 0
    for rec in (old / 'shards').glob('*/COMPLETE.json'):
        obj = json.loads(rec.read_text())
        if not obj['tests']:
            continue
        source = pd.read_csv(rec.parent / obj['attempt'] / 'matched_tests.tsv', sep='\t',
                             keep_default_na=False, na_values=[''])
        selected = data.loc[data.program_index.eq(obj['program_index'])]
        keys = ['cell', 'method', 'endpoint', 'region_class', 'strategy', 'matching_setting']
        a = source.set_index(keys).sort_index()
        b = selected.set_index(keys).sort_index()[a.columns]
        pd.testing.assert_frame_equal(a, b, check_dtype=False, rtol=1e-12, atol=1e-12)
        preserved += len(a)
    assert preserved == len(data)
    out = root / 'audit'
    out.mkdir(exist_ok=False)
    grouping = ['cell', 'region_class', 'strategy', 'matching_setting', 'method', 'endpoint']
    records = []
    for key, group in data.groupby(grouping):
        positive = group.loc[group.observed.gt(0)]
        records.append(dict(zip(grouping, key), tests=len(group), positive=len(positive),
            n_at_least20=int(group.observed_hit_snvs.ge(20).sum()),
            balanced=int(group.background_balance_status.eq('diagnostic_balance_pass').sum()),
            internal_mc_pass=int(group.calibration_status.eq('internal_mc_pass').sum()),
            movable_count80=int(group.movable_target_fraction.ge(.8).sum()),
            movable_mass80=int(group.movable_statistic_fraction.ge(.8).sum()),
            matching_ready=int(group.matching_readiness_pass.sum()),
            q_le05=int(group.q_role_family_diagnostic.le(.05).sum()),
            distributed=int(group.distributed_matched_conditional_diagnostic.sum()),
            median_movable_count_positive=float(positive.movable_target_fraction.median()),
            median_movable_mass_positive=float(positive.movable_statistic_fraction.median())))
    pd.DataFrame(records).to_csv(out / 'readiness_by_family.tsv', sep='\t', index=False, na_rep='')
    primary = data.loc[data.cell.eq('K562') & data.region_class.eq('ordinary')
                       & data.strategy.eq('chromosome') & data.matching_setting.eq('strict')]
    assert len(primary) == 1128
    # Whole primary table stays on HPC; examples are pre-existing pilot programs.
    primary.to_csv(out / 'k562_primary_diagnostics.tsv', sep='\t', index=False, na_rep='')
    examples = primary.loc[primary.human_tf_symbols.isin(['TAL1::GATA1', 'KLF10', 'ZKSCAN5', 'ZNF142'])]
    examples.to_csv(out / 'pilot_program_diagnostics.tsv', sep='\t', index=False, na_rep='')
    positive = primary.loc[primary.observed.gt(0)]
    failures = {
        'fewer_than20_hits': primary.observed_hit_snvs.lt(20),
        'maf_unbalanced_or_missing': ~primary.maf_abs_smd.le(.2),
        'gc_unbalanced_or_missing': ~primary.gc_abs_smd.le(.2),
        'binding_unbalanced_or_missing': ~primary.binding_abs_smd.le(.2),
        'count_mobility_below80_or_missing': ~primary.movable_target_fraction.ge(.8),
        'mass_mobility_below80_or_missing': ~primary.movable_statistic_fraction.ge(.8),
        'internal_mc_not_pass': ~primary.calibration_status.eq('internal_mc_pass'),
    }
    summary = dict(status='independent_audit_passed', tests=len(data), original_rows_preserved=preserved,
        primary_tests=len(primary), primary_positive=len(positive),
        primary_ready=int(primary.matching_readiness_pass.sum()),
        primary_significant=int(primary.q_role_family_diagnostic.le(.05).sum()),
        primary_distributed=int(primary.distributed_matched_conditional_diagnostic.sum()),
        all_settings_ready=int(data.matching_readiness_pass.sum()),
        all_settings_distributed=int(data.distributed_matched_conditional_diagnostic.sum()),
        primary_failure_counts_overlapping={k:int(v.sum()) for k,v in failures.items()},
        primary_calibration_status=primary.calibration_status.value_counts().to_dict(),
        primary_positive_median_movable_count=float(positive.movable_target_fraction.median()),
        primary_positive_median_movable_mass=float(positive.movable_statistic_fraction.median()),
        missing_pip_imputed=False, thresholds_changed=False,
        inference='Readiness is a technical diagnostic, not proof of biological exchangeability.')
    (out / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    (out / 'COMPLETE.json').write_text(json.dumps({p.name:digest(p) for p in out.iterdir()
                                                if p.is_file()}, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--recovery', type=Path, required=True)
    main(parser.parse_args().recovery)
