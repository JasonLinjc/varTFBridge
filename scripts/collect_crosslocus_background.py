#!/usr/bin/env python3
"""Audit full expected coverage; append v3 without changing v1/v2 fields."""
import json
import numpy as np
import pandas as pd

from crosslocus_background_common import ROOT, V2, PARENT, TRAITS, KEYS, read, sha, save_json, signature


def main():
    frames, receipts = [], []
    for trait in TRAITS:
        prepared = ROOT / 'prepared' / trait
        for motif in read(prepared / 'motifs.tsv').selected_motif_id:
            folder = ROOT / 'shards' / trait / motif
            record = json.loads((folder / 'COMPLETE.json').read_text())
            for path, digest in record['signature'].items():
                assert sha(path) == digest, path
            for name, digest in record['outputs'].items():
                assert sha(folder / record['attempt'] / name) == digest, name
            d = read(folder / record['attempt'] / 'site_background_v3.tsv.gz')
            assert len(d) == record['rows']
            frames.append(d)
            receipts.append(record)
    site = pd.concat(frames, ignore_index=True)
    expected = pd.concat([read(ROOT / 'prepared' / t / 'requests.tsv.gz') for t in TRAITS])
    assert not site.duplicated(KEYS).any()
    assert set(map(tuple, site[KEYS].to_numpy())) == set(map(tuple, expected[KEYS].to_numpy()))
    assert site.primary_n_controls.le(site.other_units_n_controls).all()
    assert site.foodie_n_controls.le(site.primary_n_controls).all()
    assert site.otherlow_n_controls.le(site.primary_n_controls).all()
    assert site.primary_n_chromosomes.le(21).all()
    assert site.loc[~site.target_joint_DNase, 'primary_n_controls'].eq(0).all()
    zero = site.primary_n_controls.eq(0)
    assert pd.to_numeric(site.loc[zero, 'primary_balanced_tail_fraction'], errors='coerce').isna().all()
    has = ~zero
    values = pd.to_numeric(site.loc[has, 'primary_balanced_tail_fraction'])
    assert values.between(0, 1).all()
    assert pd.to_numeric(site.loc[has, 'binding_abs_difference_max']).le(.1 + 1e-10).all()
    parent_site = read(V2 / 'results/site_background_v2.tsv.gz')
    local = site.merge(parent_site[KEYS + ['n_controls', 'observed_modulation']], on=KEYS, validate='one_to_one', suffixes=('', '_v2'))
    np.testing.assert_array_equal(local.local_n_controls, local.n_controls)
    np.testing.assert_allclose(local.observed_modulation, local.observed_modulation_v2, atol=1e-10, rtol=0)
    old_path = V2 / 'results/chain_evidence_v2_by_trait_method.tsv.gz'
    old = read(old_path)
    joined = old.merge(site.rename(columns={c: 'v3_' + c for c in site if c not in KEYS}), on=KEYS, how='left', sort=False, validate='many_to_one')
    pd.testing.assert_frame_equal(joined[old.columns], old)
    applies = joined.is_program_target & joined.selected_motif_id.ne('')
    assert joined.loc[applies, 'v3_primary_status'].notna().all()
    primary = joined.v3_cross_primary_support.fillna(False).astype(bool)
    sensitivity = joined.v3_cross_sensitivity_support.fillna(False).astype(bool)
    num = lambda c: pd.to_numeric(joined[c], errors='coerce')
    fm, gc = num('finemap_eligible_pip'), num('gctb_eligible_pip')
    strong = fm.ge(.9) | gc.ge(.9) | (fm.ge(.5) & gc.ge(.5))
    biology = joined.is_program_target & strong & joined.motif_screen_pass & joined.expressed_both_reps
    joined['v3_primary_candidate'] = primary & biology
    joined['v3_robust_candidate'] = primary & sensitivity & biology
    joined['v3_priority'] = 'E_incomplete_or_no_cross_support'
    joined.loc[joined.priority.str.startswith('P1') & applies, 'v3_priority'] = 'D_existing_P1_cross_unresolved'
    joined.loc[joined.v3_primary_candidate, 'v3_priority'] = 'C_primary_only_sensitivity_unresolved'
    joined.loc[joined.v3_robust_candidate, 'v3_priority'] = 'B_robust_descriptive_cross_support'
    tier_a = joined.v3_robust_candidate & joined.selected_motif_reference_supported & joined.ai_status.eq('multifamily_direction_concordant')
    joined.loc[tier_a, 'v3_priority'] = 'A_provisional_validation_priority'
    joined['v3_claim'] = 'crosslocus_descriptive_not_causal_or_FDR;local_background_retained'
    original_chain = read(V2 / 'results/chains_preserved_with_v2.tsv.gz')
    agg = joined.groupby('chain_id').agg(v3_best_exploratory_tier=('v3_priority', 'min'),
        v3_primary_candidate_records=('v3_primary_candidate', 'sum'),
        v3_robust_candidate_records=('v3_robust_candidate', 'sum'),
        v3_A_records=('v3_priority', lambda x: int(x.eq('A_provisional_validation_priority').sum()))).reset_index()
    chains = original_chain.merge(agg, on='chain_id', how='left', sort=False, validate='one_to_one')
    pd.testing.assert_frame_equal(chains[original_chain.columns], original_chain)
    out = ROOT / 'results'
    out.mkdir(exist_ok=False)
    summary = out / 'summary'
    summary.mkdir()
    site.to_csv(out / 'site_background_v3.tsv.gz', sep='\t', index=False)
    joined.to_csv(out / 'chain_evidence_v3_by_trait_method.tsv.gz', sep='\t', index=False)
    chains.to_csv(out / 'chains_preserved_with_v3.tsv.gz', sep='\t', index=False)
    joined.loc[joined.v3_primary_candidate].to_csv(out / 'primary_supported_candidate_records.tsv.gz', sep='\t', index=False)
    joined.loc[joined.v3_robust_candidate].to_csv(out / 'robust_candidate_records.tsv.gz', sep='\t', index=False)
    site.groupby(['trait', 'cell', 'primary_status']).size().rename('site_records').reset_index().to_csv(summary / 'coverage.tsv', sep='\t', index=False)
    site.groupby(['trait', 'method']).agg(records=('variant_key', 'size'),
        accessible_targets=('target_joint_DNase', 'sum'),
        primary_supported=('cross_primary_support', 'sum'),
        sensitivity_supported=('cross_sensitivity_support', 'sum'),
        median_controls=('primary_n_controls', 'median'), max_controls=('primary_n_controls', 'max'),
        median_units=('primary_n_units', 'median'), max_units=('primary_n_units', 'max'),
        median_chromosomes=('primary_n_chromosomes', 'median')).reset_index().to_csv(summary / 'site_counts.tsv', sep='\t', index=False)
    display = ['chain_id', 'rsid', 'variant_key', 'cell', 'human_tf_symbols', 'selected_motif_id',
        'selected_motif_reference_supported', 'chrom', 'fp_start', 'fp_end', 'element_id', 'element_start',
        'element_end', 'target_gene_symbol', 're2g_score', 'trait', 'method', 'method_pip',
        'priority', 'ai_status', 'v3_priority', 'v2_n_controls', 'v2_empirical_tail_rank',
        'v3_primary_status', 'v3_primary_n_controls', 'v3_primary_n_units', 'v3_primary_n_chromosomes',
        'v3_primary_balanced_tail_fraction', 'v3_primary_smoothed_chrom_tail',
        'v3_primary_bootstrap_tail_high', 'v3_primary_leave_chrom_tail_max',
        'v3_foodie_n_controls', 'v3_foodie_n_units', 'v3_foodie_n_chromosomes', 'v3_foodie_balanced_tail_fraction',
        'v3_otherlow_n_controls', 'v3_otherlow_balanced_tail_fraction', 'v3_local_comparison']
    ranked = joined.loc[joined.v3_primary_candidate | joined.priority.str.startswith('P1')].sort_values(['v3_priority', 'chain_id', 'trait', 'method'])
    ranked[display].head(300).to_csv(summary / 'candidate_records_bounded.tsv', sep='\t', index=False)
    joined.loc[joined.v3_primary_candidate, display].head(300).to_csv(summary / 'supported_records_bounded.tsv', sep='\t', index=False)
    variant_rows = []
    for (cell, key), group in ranked.groupby(['cell', 'variant_key']):
        tested = group.loc[group.is_program_target]
        variant_rows.append(dict(cell=cell, variant_key=key, rsid=group.rsid.iloc[0],
            tf_hypotheses=';'.join(sorted(set(group.human_tf_symbols))),
            gene_hypotheses=';'.join(sorted(set(group.target_gene_symbol))),
            original_P1_chains=group.loc[group.priority.str.startswith('P1'), 'chain_id'].nunique(),
            primary_candidate_records=int(group.v3_primary_candidate.sum()),
            robust_candidate_records=int(group.v3_robust_candidate.sum()),
            A_records=int(group.v3_priority.eq('A_provisional_validation_priority').sum()),
            max_control_count=int(pd.to_numeric(tested.v3_primary_n_controls, errors='coerce').max()),
            best_exploratory_tier=group.v3_priority.min(), ai_status=';'.join(sorted(set(group.ai_status)))))
    pd.DataFrame(variant_rows).to_csv(summary / 'variant_cell_review.tsv', sep='\t', index=False)
    report = dict(status='completed_append_only_audit_passed', exact_site_records=len(site),
        primary_status=site.primary_status.value_counts().to_dict(),
        primary_support_sites=int(site.cross_primary_support.sum()),
        robust_support_sites=int((site.cross_primary_support & site.cross_sensitivity_support).sum()),
        scalar_checks=sum(r['scalar_checks'] for r in receipts), old_score_comparisons=sum(r['old_site_checks'] for r in receipts),
        motif_checkpoints=len(receipts), preserved_chains=len(chains), preserved_long_records=len(joined),
        primary_candidate_records=int(joined.v3_primary_candidate.sum()),
        robust_candidate_records=int(joined.v3_robust_candidate.sum()),
        robust_candidate_variants=joined.loc[joined.v3_robust_candidate, 'variant_key'].nunique(),
        provisional_A_records=int(tier_a.sum()), provisional_A_variants=joined.loc[tier_a, 'variant_key'].nunique(),
        biological_exchangeability_validated=False, full_background_pairwise_LD_verified=False,
        uncertainty_unit='whole_chromosome', original_columns_preserved=True)
    save_json(summary / 'summary.json', report)
    save_json(out / 'COMPLETE.json', dict(signature=signature(__file__), summary=report,
        preserved_inputs={str(p): sha(p) for p in [old_path, V2 / 'results/chains_preserved_with_v2.tsv.gz',
            PARENT / 'results/program_tests.tsv.gz', PARENT / 'base/sldsc_29traits_all.tsv']}))
    print(json.dumps(report, indent=2), flush=True)


if __name__ == '__main__':
    main()
