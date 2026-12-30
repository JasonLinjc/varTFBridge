#!/usr/bin/env python3
"""Review 87 fixed P1 backgrounds without performing or selecting by outcome tests."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path('/__vartfbridge__/work/varTFBridge/foodie_genomewide_background_20261021')
OLD = ROOT.parent / 'foodie_crosslocus_background_20261021'
KEYS = ['trait', 'method', 'cell', 'variant_key', 'selected_motif_id']
HYPOTHESIS = ['cell', 'variant_key', 'selected_motif_id']
MAF_BINS = [0, .001, .005, .01, .05, .1, .2, .5]


def read(path, **kwargs):
    return pd.read_csv(path, sep='\t', **kwargs)


def weights(frame):
    """Equal chromosomes, equal groups within chromosomes, equal SNPs per group."""
    unit_n = frame.groupby('unit_id').size()
    per_chr = frame[['chrom', 'unit_id']].drop_duplicates().groupby('chrom').size()
    result = 1 / (frame.chrom.nunique() * frame.chrom.map(per_chr) * frame.unit_id.map(unit_n))
    np.testing.assert_allclose(result.sum(), 1., atol=1e-12)
    return result.to_numpy()


def metrics(frame, target):
    n, u, c = len(frame), frame.unit_id.nunique(), frame.chrom.nunique()
    result = dict(n_controls=n, n_units=u, n_chromosomes=c,
                  n_units_r2_02=frame.unit_r2_02.nunique(), balance_pass=False)
    if not n:
        return result
    w = weights(frame)
    for name, scale in [('binding', 1), ('gc_fraction', 1), ('maf', target['maf_width'])]:
        delta = (frame[name].to_numpy() - target[name]) / scale
        result.update({name + '_raw_signed': float(delta.mean()), name + '_raw_abs': float(abs(delta).mean()),
            name + '_balanced_signed': float(w @ delta), name + '_balanced_abs': float(w @ abs(delta)),
            name + '_max_abs': float(abs(delta).max())})
    result.update(max_unit_share=float(frame.unit_id.value_counts().max() / n),
        max_chrom_share=float(frame.chrom.value_counts().max() / n),
        wide_controls=int(frame.wide.sum()), wide_share=float(frame.wide.mean()),
        wide_balanced_share=float(w @ frame.wide.to_numpy()),
        max_block_Mb=float(frame.block_Mb.max()),
        target_binding_percentile=float((frame.binding <= target['binding']).mean()),
        binding_min=float(frame.binding.min()), binding_max=float(frame.binding.max()),
        known_low_pip=int(frame.known_low.sum()), unknown_pip=int(frame.unknown.sum()),
        own_pip_qc_failed_or_unusable=int(frame.bad_pip.sum()), raw_high_pip=int(frame.high.sum()),
        own_qc_passed=int(frame.own_pip_status.eq('observed_qc_passed').sum()),
        gctb_rhat_gt12=int(frame.gctb_rhat.gt(1.2).sum()),
        gctb_rhat_unavailable=int((~np.isfinite(frame.gctb_rhat)).sum()),
        gctb_skeptical=int(frame.gctb_skeptical.sum()),
        gctb_af_difference_gt01=int(frame.gctb_af_difference.gt(.1).sum()))
    result['balance_pass'] = bool(
        abs(result['binding_balanced_signed']) <= .025 + 1e-12
        and result['binding_balanced_abs'] <= .05 + 1e-12
        and abs(result['gc_fraction_balanced_signed']) <= .025 + 1e-12
        and result['gc_fraction_balanced_abs'] <= .05 + 1e-12
        and abs(result['maf_balanced_signed']) <= .25 + 1e-12
        and result['maf_balanced_abs'] <= .35 + 1e-12)
    return result


def enough(d, n, u, c):
    return d['n_controls'] >= n and d['n_units'] >= u and d['n_chromosomes'] >= c


def classify(original, clean, drop_largest):
    rules_a = dict(original_30_20_10=enough(original, 30, 20, 10),
        original_balance=original['balance_pass'],
        max_unit_share_le010=original.get('max_unit_share', 1) <= .1,
        max_chrom_share_le025=original.get('max_chrom_share', 1) <= .25,
        clean_20_15_8=enough(clean, 20, 15, 8), clean_balance=clean['balance_pass'],
        drop_largest_20_15_8=enough(drop_largest, 20, 15, 8))
    rules_b = dict(original_20_15_8=enough(original, 20, 15, 8),
        original_balance=original['balance_pass'], clean_10_8_5=enough(clean, 10, 8, 5))
    category = 'A_design_priority' if all(rules_a.values()) else ('B_conditional_design' if all(rules_b.values()) else 'C_background_improvement')
    return category, rules_a, rules_b


def strings(series):
    return ';'.join(sorted(set(str(x) for x in series.dropna() if str(x) not in ('', 'nan'))))


def main(output):
    if (output / 'COMPLETE.json').exists():
        print((output / 'COMPLETE.json').read_text())
        return
    output.mkdir(parents=True, exist_ok=False)
    assert (ROOT / 'results/COMPLETE.json').exists()
    selected = read(ROOT / 'results/summary/P1_exact_coverage_comparison.tsv')
    selected = selected.loc[selected.target_joint_DNase & selected.n_controls.ge(20)].copy()
    assert len(selected) == 87 and not selected.duplicated(KEYS).any()
    variants, units, blocks = [], [], []
    for chrom in range(1, 23):
        variants.append(read(ROOT / 'prepared' / f'chr{chrom}' / 'variants.tsv.gz',
            usecols=['variant_key', 'rsid', 'chrom', 'gc_fraction', 'gc_bin']))
        units.append(read(ROOT / 'ld' / f'chr{chrom}' / 'variant_units.tsv.gz'))
        blocks.append(read(ROOT / 'ld' / f'chr{chrom}' / 'blocks.tsv'))
    v = pd.concat(variants).set_index('variant_key')
    unit = pd.concat(units).set_index('variant_key')
    b = pd.concat(blocks)
    b = b.loc[b.threshold.eq(.1)].set_index('unit_id')
    spans = (b.end - b.start) / 1e6
    ann = {trait: read(ROOT / 'annotations' / trait / 'annotated_gwas.tsv.gz').set_index('variant_key')
           for trait in selected.trait.unique()}
    p1 = read(OLD / 'results/summary/P1_chain_local_cross_comparison.tsv')
    rows, subsets, leave_chr, members = [], [], [], []
    for motif, req in selected.groupby('selected_motif_id'):
        m = read(ROOT / 'scores' / motif / 'primary_membership.tsv.gz')
        # Intentionally do not read modulation/outcome scores.
        s = read(ROOT / 'scores' / motif / 'scored_pool.tsv.gz',
                 usecols=['variant_key', 'binding_fraction']).set_index('variant_key').binding_fraction
        groups = {k: g for k, g in m.groupby(KEYS)}
        for r in req.itertuples():
            key = {k: getattr(r, k) for k in KEYS}
            controls = groups[tuple(key[k] for k in KEYS)]
            assert len(controls) == r.n_controls and controls.control_variant_key.is_unique
            ck = controls.control_variant_key.tolist()
            a, tv = ann[r.trait].loc[ck], v.loc[r.variant_key]
            ta = ann[r.trait].loc[r.variant_key]
            method = 'finemap' if r.method == 'FINEMAP' else 'gctb'
            pip_col = 'finemap_pip' if r.method == 'FINEMAP' else 'gctb_PIP'
            f = pd.DataFrame(index=pd.Index(ck, name='control_variant_key'))
            f['chrom'], f['gc_fraction'], f['gc_bin'] = v.loc[ck, 'chrom'], v.loc[ck, 'gc_fraction'], v.loc[ck, 'gc_bin']
            f['maf'], f['binding'] = a.maf, s.loc[ck]
            f['unit_id'], f['unit_r2_02'] = unit.loc[ck, 'unit_r2_0.1'], unit.loc[ck, 'unit_r2_0.2']
            f['block_Mb'] = f.unit_id.map(spans)
            f['wide'] = f.block_Mb.gt(10)
            f['own_pip'], f['own_pip_status'] = a[pip_col], a[method + '_pip_status']
            f['known_low'] = f.own_pip_status.eq('observed_qc_passed') & f.own_pip.lt(.01)
            f['unknown'] = f.own_pip_status.eq('not_assessed_or_unmatched')
            f['bad_pip'] = ~f.own_pip_status.isin(['observed_qc_passed', 'not_assessed_or_unmatched'])
            f['high'] = a.known_raw_high_pip
            f['inside_selected_region'] = a.inside_selected_region
            f['gctb_rhat'], f['gctb_skeptical'], f['gctb_af_difference'] = a.gctb_GelmanRubin_R, a.gctb_skeptical, a.gctb_af_difference
            f['gctb_pip_status'], f['finemap_pip_status'] = a.gctb_pip_status, a.finemap_pip_status
            assert not f.chrom.eq(tv.chrom).any()
            assert a.match_stratum.eq(ta.match_stratum).all() and f.gc_bin.eq(tv.gc_bin).all()
            assert abs(f.binding - r.target_binding).le(.1 + 1e-12).all()
            assert f.block_Mb.notna().all() and f.loc[f.unknown, 'own_pip'].isna().all()
            np.testing.assert_allclose(f.own_pip.to_numpy(), controls.own_pip.to_numpy(), equal_nan=True)
            np.testing.assert_array_equal(f.own_pip_status, controls.own_pip_status)
            np.testing.assert_array_equal(f.unit_id, controls.unit_id)
            maf_bin = int(ta.match_stratum.split('|')[0])
            target = dict(binding=float(s.loc[r.variant_key]), gc_fraction=float(tv.gc_fraction),
                          maf=float(ta.maf), maf_width=MAF_BINS[maf_bin + 1] - MAF_BINS[maf_bin])
            np.testing.assert_allclose(target['binding'], r.target_binding, atol=1e-12)
            largest = f.groupby('unit_id', sort=True).size().sort_values(ascending=False, kind='stable').index[0]
            views = dict(original=f, exclude_high_pip=f.loc[~f.high],
                exclude_own_pip_qc_failure=f.loc[~f.bad_pip], known_low_pip=f.loc[f.known_low],
                unknown_pip=f.loc[f.unknown], exclude_wide=f.loc[~f.wide],
                drop_largest=f.loc[f.unit_id.ne(largest)],
                clean=f.loc[~f.high & ~f.bad_pip & ~f.wide])
            stats = {label: metrics(frame, target) for label, frame in views.items()}
            for label, values in stats.items():
                subsets.append(dict(**key, subset=label, **values))
            original, clean = stats['original'], stats['clean']
            assert original['n_units'] == r.n_units and original['n_chromosomes'] == r.n_chromosomes
            locos = []
            for chrom in sorted(f.chrom.unique()):
                values = metrics(f.loc[f.chrom.ne(chrom)], target)
                locos.append(values)
                leave_chr.append(dict(**key, removed_chromosome=chrom, **values))
            category, rules_a, rules_b = classify(original, clean, stats['drop_largest'])
            chains = p1.loc[p1.cell.eq(r.cell) & p1.variant_key.eq(r.variant_key) & p1.selected_motif_id.eq(motif)]
            assert len(chains)
            row = dict(**key, rsid=tv.rsid, tf_hypotheses=strings(chains.human_tf_symbols),
                competing_genes=strings(chains.target_gene_symbol), original_P1_chains=len(chains),
                selected_motif_reference_supported_any=bool(chains.selected_motif_reference_supported.astype(str).str.lower().eq('true').any()),
                design_category=category, low_pip_anchor=enough(stats['known_low_pip'], 10, 8, 5),
                A_failed_rules=';'.join(k for k, passed in rules_a.items() if not passed),
                B_failed_rules=';'.join(k for k, passed in rules_b.items() if not passed),
                target_binding=target['binding'], target_maf=target['maf'], target_gc_fraction=target['gc_fraction'],
                target_own_pip=ta[pip_col], target_own_pip_status=ta[method + '_pip_status'],
                largest_unit_removed=largest,
                loco_min_controls=min(x['n_controls'] for x in locos),
                loco_min_units=min(x['n_units'] for x in locos),
                loco_min_chromosomes=min(x['n_chromosomes'] for x in locos),
                loco_balance_passes=sum(x['balance_pass'] for x in locos), loco_drops=len(locos),
                loco_binding_shift_max=max(abs(x['binding_balanced_signed'] - original['binding_balanced_signed']) for x in locos),
                formal_parent_gate_passed=False, functional_priority_changed=False)
            for label in ['original', 'clean', 'known_low_pip', 'exclude_wide', 'drop_largest']:
                row.update({label + '_' + k: value for k, value in stats[label].items()})
            rows.append(row)
            for field, value in key.items():
                f['target_' + field] = value
            members.append(f.reset_index())
    result = pd.DataFrame(rows)
    assert len(result) == 87 and not result.duplicated(KEYS).any()
    result = result.sort_values(['design_category', 'clean_n_controls'] + KEYS,
                                ascending=[True, False] + [True] * len(KEYS))
    result.to_csv(output / 'all_87_record_review.tsv', sep='\t', index=False)
    pd.DataFrame(subsets).to_csv(output / 'subset_diagnostics.tsv', sep='\t', index=False)
    pd.DataFrame(leave_chr).to_csv(output / 'leave_chromosome_diagnostics.tsv', sep='\t', index=False)
    pd.concat(members, ignore_index=True).to_csv(output / 'audited_control_membership.tsv.gz', sep='\t', index=False)
    candidates = result.loc[result.design_category.ne('C_background_improvement')]
    candidates.to_csv(output / 'design_candidates_A_B.tsv', sep='\t', index=False)
    collapsed = []
    for key, g in result.groupby(HYPOTHESIS):
        collapsed.append(dict(zip(HYPOTHESIS, key), rsid=g.rsid.iloc[0], tf_hypotheses=g.tf_hypotheses.iloc[0],
            competing_genes=strings(g.competing_genes), records=len(g),
            A_records=int(g.design_category.eq('A_design_priority').sum()),
            B_records=int(g.design_category.eq('B_conditional_design').sum()),
            C_records=int(g.design_category.eq('C_background_improvement').sum()),
            low_pip_anchored_records=int(g.low_pip_anchor.sum()),
            original_controls_min=int(g.original_n_controls.min()), original_controls_max=int(g.original_n_controls.max()),
            clean_controls_min=int(g.clean_n_controls.min()), clean_controls_max=int(g.clean_n_controls.max()),
            A_trait_methods=';'.join(g.loc[g.design_category.eq('A_design_priority'), 'trait'] + '/' + g.loc[g.design_category.eq('A_design_priority'), 'method']),
            B_trait_methods=';'.join(g.loc[g.design_category.eq('B_conditional_design'), 'trait'] + '/' + g.loc[g.design_category.eq('B_conditional_design'), 'method'])))
    collapsed = pd.DataFrame(collapsed).sort_values(['A_records', 'B_records', 'clean_controls_max'], ascending=False)
    collapsed.to_csv(output / 'variant_cell_motif_review.tsv', sep='\t', index=False)
    summary = dict(records=len(result), unique_variants=result.variant_key.nunique(),
        variant_cell_motif_hypotheses=len(collapsed), categories=result.design_category.value_counts().to_dict(),
        low_pip_anchored_records=int(result.low_pip_anchor.sum()),
        original_balance_pass=int(result.original_balance_pass.sum()), clean_balance_pass=int(result.clean_balance_pass.sum()),
        PIP_missing_imputed=False, formal_calibration_test_run=False, parent_threshold_changed=False,
        functional_priority_changed=False)
    (output / 'COMPLETE.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2), flush=True)
    print(collapsed.to_string(index=False), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    main(p.parse_args().output)
