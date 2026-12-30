#!/usr/bin/env python3
"""Frozen background/cap sensitivities; never promote a diagnostic to primary."""
import argparse
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from compare_nfat_low_pip_backgrounds import method_masks, matching_pool
from integrate_nfat_chain_calibration import BASE, KEY, digest, read
from run_nfat_capped_matching import fit_capped
from run_nfat_continuous_matching import freeze_json
from run_motif_perturbation_pilot import MAF_BINS

BASELINE = BASE / 'foodie_nfat_low_pip_comparison_20261021/recovery_roundtrip/baseline'
SUPPLEMENT = BASE / 'foodie_nfat_control_finemap_20261021'
CAPS = (.01, .015, .02)
# name, adjacent-bin constraint, MAF/GC/binding calipers, keep >10 Mb groups
DESIGNS = (
    ('original', True, .05, .10, .10, False),
    ('no_bin_gate', False, .05, .10, .10, False),
    ('wider_MAF_GC', False, .07, .15, .10, False),
    ('wider_binding', True, .05, .10, .15, False),
    ('wider_joint', False, .07, .15, .15, False),
    ('keep_large_LD', True, .05, .10, .10, True),
)


def select_design(pool, target, design):
    _, bins, maf, gc, binding, wide = design
    keep = (pool.chrom.ne('chr21') & pool.chrom.ne(target['chrom'])
            & pool.unit_id.ne(target['unit_id']))
    if not wide:
        keep &= ~pool.wide
    if bins:
        keep &= (pool.maf_bin.sub(target['maf_bin']).abs().le(1)
                 & pool.gc_bin.sub(target['gc_bin']).abs().le(1))
    for field, limit in [('maf', maf), ('gc_fraction', gc), ('binding', binding)]:
        keep &= pool[field].sub(target[field]).abs().le(limit + 1e-12)
    return pool.loc[keep].copy()


def domain_truncated(target, design):
    # Frozen source: target MAF bin 4 +/-2 => [.005,.5], GC bin5 +/-2 => [.3,.8).
    # Intersect calipers with biological bounds and any retained discrete bin gate.
    ml, mu = max(0, target['maf'] - design[2]), min(.5, target['maf'] + design[2])
    gl, gu = max(0, target['gc_fraction'] - design[3]), min(1, target['gc_fraction'] + design[3])
    if design[1]:
        mb, gb = int(target['maf_bin']), int(target['gc_bin'])
        ml, mu = max(ml, MAF_BINS[max(0, mb - 1)]), min(mu, MAF_BINS[min(7, mb + 2)])
        gl, gu = max(gl, max(0, gb - 1) / 10), min(gu, min(10, gb + 2) / 10)
    return bool(ml < .005 - 1e-12 or mu > .5 + 1e-12
                or gl < .3 - 1e-12 or gu > .8 + 1e-12)


def snapshot(source, remember, out):
    manifest = read(remember(SUPPLEMENT / 'manifest.tsv'))
    frozen = read(remember(SUPPLEMENT / 'controls.frozen.tsv'))
    assert len(frozen) == 124 and frozen.control_variant_key.is_unique
    rows = []
    completed = []
    for locus in manifest.itertuples():
        root = SUPPLEMENT / 'loci' / locus.locus_id
        receipt = root / 'COMPLETE.json'
        if not receipt.exists():
            continue
        info = json.loads(remember(receipt).read_text())
        path = remember(root / 'control_results.tsv')
        assert digest(path) == info['results_sha256']
        d = read(path)
        assert set(d.control_variant_key) == set(locus.controls.split(';'))
        assert d['mode'].eq(locus.mode).all()
        assert d.locus_id.eq(locus.locus_id).all()
        good = d.loc[d.low_pip_pass]
        assert (good.variant_qc_pass & good.region_qc_pass & good.target_replicate_stable).all()
        assert good.pip_max.between(0, .01, inclusive='left').all()
        rows.append(d)
        completed.append(locus.locus_id)
    evidence = pd.concat(rows, ignore_index=True)
    assert not evidence.duplicated(['control_variant_key', 'mode']).any()
    evidence.to_csv(out / 'completed_control_evidence.tsv.gz', sep='\t', index=False)
    sets = {m: set(evidence.loc[evidence['mode'].eq(m) & evidence.low_pip_pass,
                               'control_variant_key']) for m in ['primary', 'wide']}
    good = sets['primary'] & sets['wide']
    assert good <= set(frozen.control_variant_key) <= set(source.control_variant_key)
    source = source.copy()
    chosen = source.control_variant_key.isin(good)
    assert source.loc[chosen, 'finemap_pip'].isna().all()
    source['supplement_robust_low'] = chosen
    for mode in ['primary', 'wide']:
        d = evidence.loc[evidence['mode'].eq(mode)].set_index('control_variant_key')
        source[f'supplement_{mode}_pip'] = source.control_variant_key.map(d.pip_max)
    info = dict(planned_regions=len(manifest), completed_regions=len(completed),
                completed_loci=completed, dual_window_pass=len(good),
                primary_pass=len(sets['primary']), wide_pass=len(sets['wide']),
                partial=len(completed) != len(manifest),
                snapshot_utc=datetime.now(timezone.utc).isoformat())
    freeze_json(out / 'snapshot.json', info)
    return source, info


def main(args):
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    hashes = {}

    def remember(path):
        hashes[str(path)] = digest(path)
        return path

    receipt = json.loads(remember(BASELINE / 'COMPLETE.json').read_text())
    for name in ['source_with_separate_method_flags.tsv.gz', 'pseudo_target_cohort.tsv']:
        assert digest(remember(BASELINE / name)) == receipt['outputs_sha256'][name]
    original = read(BASELINE / 'source_with_separate_method_flags.tsv.gz')
    assert original.control_variant_key.is_unique and len(original) == 30248
    source, snap = snapshot(original, remember, out)
    source.to_csv(out / 'source_snapshot.tsv.gz', sep='\t', index=False)
    target = source.loc[source.control_variant_key.eq(KEY)].iloc[0].to_dict()
    pseudo_keys = read(BASELINE / 'pseudo_target_cohort.tsv').control_variant_key
    pseudos = source.set_index('control_variant_key', drop=False).loc[pseudo_keys]
    assert len(pseudos) == 98 and pseudos.chrom.nunique() == 21
    freeze_json(out / 'design.json', dict(designs=DESIGNS, caps=CAPS,
        group_cap=.05, chromosome_cap=.1, exact_means=['maf', 'gc_fraction', 'binding'],
        absolute_balance_limits=[.0175, .05, .05],
        inference='Developmental feasibility only; no p/FDR; no primary promotion',
        validation='Same 98 outcome-blind pseudo-targets; exclude their entire chromosome',
        baseline_receipt_sha256=digest(BASELINE / 'COMPLETE.json')))
    targets, weights, validations, deletions = [], [], [], []
    for vintage, frame in [('baseline', original), ('partial_supplement', source)]:
        for method, mask in method_masks(frame).items():
            pool = matching_pool(frame, mask)
            base_keys = set(select_design(pool, target, DESIGNS[0]).control_variant_key)
            for design in DESIGNS:
                members = select_design(pool, target, design)
                for cap in CAPS:
                    ident = dict(vintage=vintage, method=method, design=design[0], snp_cap=cap)
                    stats, w = fit_capped(members, target, cap)
                    row = dict(ident, **{k: v for k, v in stats.items() if k != 'snp_cap'},
                               domain_truncated=domain_truncated(target, design),
                               new_to_original=len(set(members.control_variant_key) - base_keys))
                    if stats['matching_pass']:
                        row['new_to_original_mass'] = float(w.loc[~w.control_variant_key.isin(base_keys), 'weight'].sum())
                        row['supplement_mass'] = float(w.loc[w.supplement_robust_low, 'weight'].sum())
                        row['large_LD_mass'] = float(w.loc[w.wide, 'weight'].sum())
                    targets.append(row)
                    weights.append(w.assign(**ident))
                    if vintage == 'baseline':
                        continue
                    # Predeclared deletion tests on every feasible target configuration.
                    if stats['matching_pass']:
                        for column, mode in [('chrom', 'LOCO'), ('unit_id', 'LOGO')]:
                            for value in sorted(members[column].unique()):
                                m, _ = fit_capped(members.loc[members[column].ne(value)], target, cap)
                                deletions.append(dict(ident, mode=mode, removed=value,
                                    matching_pass=m['matching_pass'], failure=m['failure']))
                    for pseudo in pseudos.to_dict('records'):
                        d = select_design(pool, pseudo, design)
                        assert not d.chrom.isin(['chr21', pseudo['chrom']]).any()
                        m, _ = fit_capped(d, pseudo, cap)
                        validations.append(dict(ident, pseudo_key=pseudo['control_variant_key'],
                            pseudo_chrom=pseudo['chrom'], domain_truncated=domain_truncated(pseudo, design),
                            matching_pass=m['matching_pass'], original_support_pass=m['primary_readiness_pass'],
                            eligible_n=len(d), failure=m['failure']))
                print(vintage, method, design[0], len(members), flush=True)
    t, v = pd.DataFrame(targets), pd.DataFrame(validations)
    deletion = pd.DataFrame(deletions)
    summaries = []
    for (method, design, cap), d in v.groupby(['method', 'design', 'snp_cap']):
        ch = d.groupby('pseudo_chrom').matching_pass.mean()
        row = dict(method=method, design=design, snp_cap=cap, n=len(d),
                   matched=int(d.matching_pass.sum()), matching_fraction=float(d.matching_pass.mean()),
                   min_chromosome_fraction=float(ch.min()), chromosomes=len(ch),
                   domain_truncated_n=int(d.domain_truncated.sum()),
                   original_support_pass=int(d.original_support_pass.sum()),
                   exploratory_feasibility_gate=bool(d.matching_pass.mean() >= .8
                       and len(ch) >= 10 and ch.ge(.5).all()))
        for mode in ['LOCO', 'LOGO']:
            z = deletion.loc[deletion.method.eq(method) & deletion.design.eq(design)
                             & deletion.snp_cap.eq(cap) & deletion['mode'].eq(mode)] if len(deletion) else deletion
            row[mode + '_n'] = len(z)
            row[mode + '_matched'] = int(z.matching_pass.sum()) if len(z) else 0
        summaries.append(row)
    t.to_csv(out / 'target_summary.tsv', sep='\t', index=False)
    pd.concat(weights, ignore_index=True).to_csv(out / 'target_weights.tsv.gz', sep='\t', index=False)
    v.to_csv(out / 'heldout_results.tsv.gz', sep='\t', index=False)
    deletion.to_csv(out / 'deletion_results.tsv.gz', sep='\t', index=False)
    pd.DataFrame(summaries).to_csv(out / 'validation_summary.tsv', sep='\t', index=False)
    assert len(t) == 108 and len(v) == 5292
    assert all(digest(p) == h for p, h in hashes.items()), 'Frozen inputs changed'
    freeze_json(out / 'COMPLETE.json', dict(lifecycle='completed_design_sensitivity',
        snapshot=snap, inputs_sha256=hashes, target_tests=len(t), heldout_tests=len(v),
        primary_analysis_modified=False, formal_calibration=False, pip_imputed=False,
        selected_new_primary=False, source_is_full_genome=False,
        inherited_gwfm_annotation_flags=receipt['qc']['annotation_rhat_flags'],
        outputs_sha256={p.name: digest(p) for p in out.iterdir() if p.is_file()}))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    main(p.parse_args())
