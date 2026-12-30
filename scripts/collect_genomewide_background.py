#!/usr/bin/env python3
"""Audit and summarize coverage; keep previous inferential results untouched."""
import json
import subprocess

import numpy as np
import pandas as pd

from genomewide_background_common import ROOT, OLD, TRAITS, KEYS, read, sha, start, finish, write_json


def main():
    subprocess.run(['sha256sum', '--check', str(ROOT / 'downstream.sha256')], check=True)
    out = ROOT / 'results'
    if not start(out):
        return
    summary = out / 'summary'
    summary.mkdir()
    old = read(OLD / 'results/site_background_v3.tsv.gz')
    expected = old[KEYS].sort_values(KEYS).reset_index(drop=True)
    frames, score_checks = [], 0
    for motif in sorted(old.selected_motif_id.unique()):
        folder = ROOT / 'scores' / motif
        receipt = json.loads((folder / 'COMPLETE.json').read_text())
        for name, digest in receipt['outputs'].items():
            assert sha(folder / name) == digest
        frames.append(read(folder / 'coverage.tsv.gz'))
        score_checks += receipt['exact_target_checks']
    d = pd.concat(frames, ignore_index=True)
    assert not d.duplicated(KEYS + ['background', 'caliper']).any()
    main_rows = d.loc[d.background.eq('genomewide') & d.caliper.eq(.1)].copy()
    pd.testing.assert_frame_equal(main_rows[KEYS].sort_values(KEYS).reset_index(drop=True), expected)
    assert score_checks == len(old)
    assert (d.known_qc_passed + d.unknown_pip + d.unavailable_or_qc_failed == d.n_controls).all()
    for field in ['n_controls', 'n_units', 'n_chromosomes', 'n_units_r2_02']:
        wide = d.loc[d.background.eq('genomewide')].pivot(index=KEYS, columns='caliper', values=field).sort_index(axis=1)
        assert (wide.diff(axis=1).iloc[:, 1:] >= 0).all().all()
    p1 = read(OLD / 'results/summary/P1_chain_local_cross_comparison.tsv')
    p1keys = set(zip(p1.cell, p1.variant_key, p1.selected_motif_id))
    d['original_P1'] = [(c, k, m) in p1keys for c, k, m in zip(d.cell, d.variant_key, d.selected_motif_id)]
    summaries = []
    for label, frame in [('all', d), ('P1', d.loc[d.original_P1])]:
        for (trait, cell, background, caliper), group in frame.groupby(['trait', 'cell', 'background', 'caliper']):
            applicable = group.loc[group.target_joint_DNase]
            summaries.append(dict(group=label, trait=trait, cell=cell, background=background, caliper=caliper,
                records=len(group), applicable=len(applicable),
                zero_controls=int(applicable.n_controls.eq(0).sum()),
                median_controls=float(applicable.n_controls.median()) if len(applicable) else np.nan,
                at_least_20=int(applicable.n_controls.ge(20).sum()), adequate=int(applicable.adequate.sum()),
                memberships=int(applicable.n_controls.sum()), unknown_pip_memberships=int(applicable.unknown_pip.sum())))
    pd.DataFrame(summaries).to_csv(summary / 'coverage_by_trait_cell.tsv', sep='\t', index=False)
    overview = []
    for label, frame in [('all', d), ('P1', d.loc[d.original_P1])]:
        for (background, caliper), group in frame.groupby(['background', 'caliper']):
            a = group.loc[group.target_joint_DNase]
            overview.append(dict(group=label, background=background, caliper=caliper,
                records=len(group), applicable=len(a), zero_controls=int(a.n_controls.eq(0).sum()),
                median_controls=float(a.n_controls.median()), at_least_20=int(a.n_controls.ge(20).sum()),
                adequate=int(a.adequate.sum()), memberships=int(a.n_controls.sum()),
                unknown_pip_memberships=int(a.unknown_pip.sum())))
    pd.DataFrame(overview).to_csv(summary / 'coverage_overview.tsv', sep='\t', index=False)
    d.to_csv(out / 'all_coverage_sensitivity.tsv.gz', sep='\t', index=False)
    comparison = main_rows.merge(old[KEYS + ['primary_status']], on=KEYS, validate='one_to_one')
    comparison.to_csv(out / 'v3_v4_coverage_comparison.tsv.gz', sep='\t', index=False)
    is_p1 = [(c, k, m) in p1keys for c, k, m in zip(comparison.cell, comparison.variant_key, comparison.selected_motif_id)]
    comparison.loc[is_p1].to_csv(summary / 'P1_exact_coverage_comparison.tsv', sep='\t', index=False)
    ld_records, prep_records = [], []
    all_variants = []
    for chrom in range(1, 23):
        prep = ROOT / 'prepared' / f'chr{chrom}'
        ldir = ROOT / 'ld' / f'chr{chrom}'
        precord = json.loads((prep / 'COMPLETE.json').read_text())
        lrecord = json.loads((ldir / 'COMPLETE.json').read_text())
        assert precord['variants'] == lrecord['variants']
        all_variants.append(read(prep / 'variants.tsv.gz')[['variant_key', 'chrom', 'pos0']])
        prep_records.append(dict(chrom=chrom, variants=precord['variants'], **precord['counts']))
        for threshold, info in lrecord['thresholds'].items():
            ld_records.append(dict(chrom=chrom, threshold=threshold, **info))
    pd.DataFrame(prep_records).to_csv(summary / 'preparation.tsv', sep='\t', index=False)
    pd.DataFrame(ld_records).to_csv(summary / 'ld_groups.tsv', sep='\t', index=False)
    annotation = {t: json.loads((ROOT / 'annotations' / t / 'COMPLETE.json').read_text()) for t in TRAITS}
    write_json(summary / 'pip_availability.json', annotation)
    # Explicit missing-versus-zero audit on persisted data, independent of the annotator.
    for trait in TRAITS:
        a = read(ROOT / 'annotations' / trait / 'annotated_gwas.tsv.gz')
        for name, column in [('finemap', 'finemap_pip'), ('gctb', 'gctb_PIP')]:
            assert a.loc[a[name + '_pip_status'].eq('not_assessed_or_unmatched'), column].isna().all()
            assert a.loc[a[name + '_pip_status'].eq('observed_qc_passed'), column].between(0, 1).all()
    # Independent membership count audit for fixed deterministic motif sample.
    audit_count = 0
    selected_motifs = sorted(old.selected_motif_id.unique())[::max(1, old.selected_motif_id.nunique() // 12)]
    for motif in selected_motifs:
        m = read(ROOT / 'scores' / motif / 'primary_membership.tsv.gz')
        assert not m.duplicated(KEYS + ['control_variant_key']).any()
        target_chrom = m.variant_key.str.split(':').str[0]
        control_chrom = m.control_variant_key.str.split(':').str[0]
        assert target_chrom.ne(control_chrom).all()
        got = m.groupby(KEYS).size().rename('audit_n').reset_index()
        checks = main_rows.loc[main_rows.selected_motif_id.eq(motif)].merge(got, on=KEYS, how='left', validate='one_to_one')
        # fillna is only a missing membership count, never a PIP.
        assert checks.audit_n.fillna(0).eq(checks.n_controls).all()
        assert m.loc[m.own_pip_status.eq('not_assessed_or_unmatched'), 'own_pip'].isna().all()
        audit_count += len(checks)
    details = dict(exact_records=len(main_rows), expected_records=len(old),
        target_score_checks=score_checks, membership_count_checks=audit_count,
        genomewide_variants=len(pd.concat(all_variants).drop_duplicates('variant_key')),
        preserved_old_results=True, missing_pip_imputed=False,
        endpoint='coverage_only_no_pvalues_no_candidate_promotion')
    write_json(summary / 'summary.json', details)
    finish(out, **details)
    print(json.dumps(details, indent=2), flush=True)
    print(pd.DataFrame(overview).to_string(index=False), flush=True)


if __name__ == '__main__':
    main()
