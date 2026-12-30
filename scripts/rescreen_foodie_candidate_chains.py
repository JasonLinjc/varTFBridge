#!/usr/bin/env python3
"""Preserve networks/calibration and rescreen other evidence-rich hypotheses."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path('/__vartfbridge__/work/varTFBridge')
NETWORK = BASE / 'foodie_bulk_network_v1_20261021/results'
BACKGROUND = BASE / 'foodie_genomewide_background_20261021'
HELD_KEY = '21:34908600:T>C'


def read(path, **kwargs):
    return pd.read_csv(path, sep='\t', low_memory=False, **kwargs)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def strings(series):
    return ';'.join(sorted({str(v) for v in series.dropna() if str(v)}))


def method_discrepancy(f, g):
    return ((f.ge(.1) & g.lt(.01)) | (g.ge(.1) & f.lt(.01))) & f.notna() & g.notna()


def evidence_tier(row):
    if row['variant_key'] == HELD_KEY:
        return 'H_preserved_NFAT_pilot'
    if not row['expressed_both_reps'] or not row['motif_screen_pass']:
        return 'Z_incomplete_chain'
    if row['method_discrepancy_any'] or row['ai_status'] == 'direction_conflict':
        return 'E_discrepancy_review'
    if row['priority'].startswith('P1'):
        if (row['dual_method_strong_any'] and row['cell'] == 'K562'
                and row['ai_status'] == 'multifamily_direction_concordant'):
            return 'A_integrated_priority_uncalibrated'
        return 'B_strong_genetics_partial_support'
    if (row['selected_motif_reference_supported']
            and row['ai_status'] == 'multifamily_direction_concordant'):
        return 'C_reference_motif_moderate_genetics'
    return 'D_retained_secondary'


def crispr_status(d):
    valid = d.loc[d.ValidConnection]
    pos = valid.loc[valid.Regulated]
    neg = valid.loc[~valid.Regulated & valid.PowerAtEffectSize20.ge(.8)]
    status = ('positive_and_powered_negative' if len(pos) and len(neg) else
              'positive' if len(pos) else 'powered_negative' if len(neg) else
              'negative_low_power' if len(valid) else 'invalid_only' if len(d) else 'not_tested')
    return status, pos


def main(args):
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    inputs = {}

    def remember(path):
        inputs[str(path)] = sha(path)
        return path

    manifest = json.loads(remember(NETWORK / 'output_manifest.json').read_text())
    source_files = ['chains/all_candidate_chains.tsv.gz', 'evidence/all_projection_eligibility.tsv.gz']
    for name in source_files:
        assert sha(remember(NETWORK / name)) == manifest[name]['sha256']
    original = read(NETWORK / source_files[0])
    e = read(NETWORK / source_files[1])
    assert len(original) == 17131 and original.chain_id.is_unique
    assert not e.duplicated(['cell', 'variant_key', 'trait']).any()
    held_receipts = [BASE / 'foodie_nfat_background_design_20261021/results/COMPLETE.json',
                     BASE / 'foodie_nfat_background_design_20261021/domain_audit/COMPLETE.json',
                     BASE / 'foodie_nfat_low_pip_comparison_20261021/recovery_roundtrip/baseline/COMPLETE.json']
    for path in held_receipts:
        remember(path)
    # Use selected trait evidence, not maxima from excluded or failed-QC records.
    e = e.loc[e.selected & ~e.oversized].copy()
    assert e.loc[e.finemap_eligible_pip.notna(), 'finemap_qc_screen'].all()
    assert e.loc[e.gctb_eligible_pip.notna(), 'gctb_qc_screen'].all()
    e['same_trait_dual_strong'] = e.finemap_eligible_pip.ge(.5) & e.gctb_eligible_pip.ge(.5)
    e['same_trait_method_discrepancy'] = method_discrepancy(e.finemap_eligible_pip, e.gctb_eligible_pip)
    genetics = []
    for (cell, key), d in e.groupby(['cell', 'variant_key']):
        genetics.append(dict(cell=cell, variant_key=key,
            dual_method_strong_any=bool(d.same_trait_dual_strong.any()),
            dual_method_strong_traits=strings(d.loc[d.same_trait_dual_strong, 'trait']),
            method_discrepancy_any=bool(d.same_trait_method_discrepancy.any()),
            method_discrepancy_traits=strings(d.loc[d.same_trait_method_discrepancy, 'trait']),
            finemap_max_qc=d.finemap_eligible_pip.max(), gctb_max_qc=d.gctb_eligible_pip.max(),
            regional_ids=strings(d.locus_id)))
    chains = original.merge(pd.DataFrame(genetics), on=['cell', 'variant_key'],
                            how='left', validate='many_to_one')
    assert chains.dual_method_strong_any.notna().all()
    units = []
    for chrom in sorted(chains.chrom.unique(), key=lambda c: int(c[3:])):
        p = BACKGROUND / 'ld' / chrom / 'variant_units.tsv.gz'
        d = read(remember(p), usecols=['variant_key', 'unit_r2_0.1', 'unit_r2_0.2'])
        units.append(d.loc[d.variant_key.isin(chains.variant_key)])
    units = pd.concat(units, ignore_index=True)
    assert units.variant_key.is_unique
    chains = chains.merge(units, on='variant_key', how='left', validate='many_to_one')
    chains['ld_group_available'] = chains['unit_r2_0.1'].notna()
    chains['evidence_tier'] = chains.apply(evidence_tier, axis=1)
    # Spatial and expression checks are chain-specific, not inferred from rsID alone.
    pos0 = chains.variant_key.str.split(':').str[1].astype(int) - 1
    ref_end = pos0 + chains.ref.str.len()
    assert (pos0.ge(chains.fp_start) & ref_end.le(chains.fp_end)
            & pos0.ge(chains.element_start) & ref_end.le(chains.element_end)).all()
    assert chains.loc[chains.expressed_both_reps,
        ['tf_tpm_rep1', 'tf_tpm_rep2', 'target_tpm_rep1', 'target_tpm_rep2']].ge(1).all().all()
    # Carry coverage only; adequate counts are not formal calibration.
    cov = read(remember(BACKGROUND / 'results/v3_v4_coverage_comparison.tsv.gz'))
    ck = ['cell', 'variant_key', 'selected_motif_id']
    covsum = cov.groupby(ck).agg(background_records=('trait', 'size'),
        background_controls_min=('n_controls', 'min'), background_controls_max=('n_controls', 'max'),
        background_low_pip_max=('known_low_pip', 'max'),
        background_count_gate_records=('adequate', 'sum')).reset_index()
    chains = chains.merge(covsum, on=ck, how='left', validate='many_to_one')
    chains['calibration_status'] = np.where(chains.variant_key.eq(HELD_KEY),
        'preserved_NFAT_pilot_unresolved', 'not_certified_background_results_preserved')
    chains['calibration_used_as_ranking_gate'] = False
    # Recheck benchmark coordinates against this chain; never transfer tests across cells/genes.
    tests = read(remember(BASE / 'crispr_coloc_chain_review_20260921/input/EPCrisprBenchmark_ensemble_data_GRCh38.tsv.gz'))
    groups = {k: d for k, d in tests.groupby(['CellType', 'chrom', 'measuredGeneSymbol'])}
    evidence, cache = [], {}
    for r in chains.itertuples():
        key = (r.cell, r.variant_key, r.footprint_id, r.target_gene_symbol)
        if key not in cache:
            d = groups.get((r.cell, r.chrom, r.target_gene_symbol), tests.iloc[:0])
            d = d.loc[d.chromStart.lt(r.fp_end) & d.chromEnd.gt(r.fp_start)]
            status, positive = crispr_status(d)
            pos = int(r.variant_key.split(':')[1]) - 1
            direct = positive.chromStart.le(pos) & positive.chromEnd.ge(pos + len(r.ref))
            cache[key] = dict(crispr_overlap_status=status, crispr_tests=len(d),
                crispr_positive_direct_ref_overlap=bool(direct.any()),
                crispr_positive_datasets=strings(positive.Dataset),
                crispr_positive_references=strings(positive.Reference))
        evidence.append(dict(chain_id=r.chain_id, **cache[key]))
    chains = chains.merge(pd.DataFrame(evidence), on='chain_id', validate='one_to_one')
    # Preserve historical locus annotations separately; do not infer selected-TF ChIP binding.
    hist = read(remember(BASE / 'crispr_coloc_chain_review_20260921/evidence_pairs.tsv'))
    historical = []
    for (key, gene), d in hist.groupby(['variant_key', 'gene']):
        assert len(d) == 1
        r = d.iloc[0]
        historical.append(dict(cell='K562', variant_key=key, target_gene_symbol=gene,
            historical_coloc_PP_H4=r.coloc_PP_H4,
            historical_coloc_conservative=r.coloc_PP_H4_conservative,
            historical_coloc_trait=r.coloc_best_trait,
            historical_coloc_tissue=r.coloc_best_tissue,
            historical_coloc_top_rsid=r.coloc_top_shared_rsid,
            historical_tf_label=r.previous_prioritized_tf,
            historical_chip_flag=r.previous_K562_ChIP_support))
    chains = chains.merge(pd.DataFrame(historical), on=['cell', 'variant_key', 'target_gene_symbol'],
                          how='left', validate='many_to_one')
    chains['historical_binding_or_coloc_used_as_ranking_gate'] = False
    # Verify all original data columns unchanged, including missing PIP strings.
    pd.testing.assert_frame_equal(original.set_index('chain_id').sort_index(),
        chains.set_index('chain_id')[original.columns.drop('chain_id')].sort_index())
    chains.to_csv(out / 'all_chains_preserved_with_review.tsv.gz', sep='\t', index=False)
    e.to_csv(out / 'trait_method_evidence.tsv.gz', sep='\t', index=False)
    ranked = chains.sort_values(['evidence_tier', 'selected_motif_reference_supported',
        'candidate_genes_at_variant_cell', 'strongest_qc_pip', 're2g_score', 'chain_id'],
        ascending=[True, False, True, False, False, True])
    summaries = []
    for (cell, key), d in ranked.groupby(['cell', 'variant_key'], sort=False):
        best = d.iloc[0]
        peer = d.loc[d.evidence_tier.eq(best.evidence_tier)]
        record = {c: best[c] for c in ['cell', 'variant_key', 'rsid', 'evidence_tier',
            'unit_r2_0.1', 'ld_group_available', 'priority', 'traits', 'dual_method_strong_traits',
            'method_discrepancy_traits', 'finemap_max_qc', 'gctb_max_qc', 'genetic_evidence',
            'ai_status', 'ai_direction', 'candidate_genes_at_variant_cell',
            'candidate_tf_programs_at_variant_cell', 'calibration_status']}
        record.update(chain_count=len(d), best_stratum_chains=len(peer),
            reference_supported_chains=int(peer.selected_motif_reference_supported.sum()),
            prioritized_genes=strings(peer.target_gene_symbol),
            prioritized_tf_hypotheses=strings(peer.human_tf_symbols),
            all_competing_genes=strings(d.target_gene_symbol),
            reference_supported_tf_hypotheses=strings(peer.loc[peer.selected_motif_reference_supported, 'human_tf_symbols']),
            representative_chain_id=best.chain_id, representative_element_id=best.element_id,
            representative_gene=best.target_gene_symbol, representative_tf=best.human_tf_symbols,
            representative_re2g_score=best.re2g_score,
            matched_crispr_statuses=strings(peer.crispr_overlap_status),
            direct_positive_crispr_any=bool(peer.crispr_positive_direct_ref_overlap.any()))
        summaries.append(record)
    summary = pd.DataFrame(summaries)
    summary['ld_representative_within_cell'] = (summary.ld_group_available
        & ~summary.duplicated(['cell', 'unit_r2_0.1']))
    summary['ld_representative_is_navigation_not_causality'] = True
    summary.to_csv(out / 'variant_cell_review.tsv', sep='\t', index=False)
    # Bounded deliverable: all A/B plus up to five C and five discrepancy variants per cell.
    primary = summary.loc[summary.evidence_tier.str.startswith(('A_', 'B_'))]
    extra = pd.concat([summary.loc[summary.evidence_tier.str.startswith(prefix)]
                       .groupby('cell', sort=False).head(5) for prefix in ['C_', 'E_']])
    shortlist = pd.concat([primary, extra], ignore_index=True)
    shortlist.to_csv(out / 'review_shortlist.tsv', sep='\t', index=False)
    selected = chains.merge(shortlist[['cell', 'variant_key']], on=['cell', 'variant_key'],
                            how='inner', validate='many_to_one')
    selected = selected.loc[~selected.evidence_tier.str.startswith('Z_')]
    selected.to_csv(out / 'shortlist_all_competing_chains.tsv.gz', sep='\t', index=False)
    evidence_short = e.merge(shortlist[['cell', 'variant_key']], on=['cell', 'variant_key'],
                             how='inner', validate='many_to_one')
    evidence_short.to_csv(out / 'shortlist_trait_method_evidence.tsv', sep='\t', index=False)
    summary.loc[summary.variant_key.eq(HELD_KEY)].to_csv(out / 'held_NFAT_records.tsv', sep='\t', index=False)
    counts = summary.groupby(['cell', 'evidence_tier']).agg(
        variant_cell_records=('variant_key', 'size'),
        mapped_LD_groups=('unit_r2_0.1', 'nunique')).reset_index()
    counts.to_csv(out / 'stratum_counts.tsv', sep='\t', index=False)
    assert not shortlist.variant_key.eq(HELD_KEY).any()
    assert len(chains) == len(original) and chains.chain_id.is_unique
    assert all(sha(p) == h for p, h in inputs.items()), 'Source changed'
    receipt = dict(lifecycle='completed_evidence_rescreen', source_chains=len(original),
        source_variants=int(original.variant_key.nunique()), variant_cell_records=len(summary),
        shortlist_records=len(shortlist), shortlist_variants=int(shortlist.variant_key.nunique()),
        highest_tier_variants=int(primary.loc[primary.evidence_tier.str.startswith('A_'), 'variant_key'].nunique()),
        held_variant=HELD_KEY, formal_calibration=False, old_results_modified=False,
        prior_nfAT_receipts_preserved=[str(p) for p in held_receipts],
        inputs_sha256=inputs, outputs_sha256={p.name: sha(p) for p in out.iterdir() if p.is_file()})
    with (out / 'COMPLETE.json').open('x') as handle:
        json.dump(receipt, handle, indent=2, allow_nan=False)
    print(json.dumps({k: v for k, v in receipt.items() if not k.endswith('sha256')}, indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    main(p.parse_args())
