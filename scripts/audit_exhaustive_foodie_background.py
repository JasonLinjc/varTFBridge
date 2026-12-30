#!/usr/bin/env python3
"""Independently reconstruct fixed-position site records and audit preserved inputs."""
import json
import numpy as np
import pandas as pd

from expand_foodie_site_background import ROOT, PARENT, TRAITS, read, sha, PFMS
from run_motif_perturbation_pilot import load_pwms, score_scalar, Intervals


def main():
    sites = read(ROOT / 'results/site_background_v2.tsv.gz')
    tracks_receipt = json.loads((PARENT / 'base/dnase_receipt.json').read_text())
    tracks = {c: Intervals([r['path'] for r in tracks_receipt['files'] if r['cell'] == c])
              for c in ('K562', 'GM12878', 'HepG2')}
    checked = []
    scalar_count = 0
    for trait in TRAITS:
        prepared = ROOT / 'prepared' / trait
        manifest = json.loads((prepared / 'input_manifest.json').read_text())
        for path, digest in manifest.items():
            assert sha(path) == digest, ('input_changed', path)
        all_rows = sites.loc[sites.trait.eq(trait)].sort_values(
            ['n_controls', 'method', 'cell', 'variant_key', 'selected_motif_id'])
        rows = all_rows.iloc[sorted({0, len(all_rows) // 2, len(all_rows) - 1})]
        # Additional user-highlighted locus, resolved from upstream rsID not assumed position.
        chains = read(PARENT / 'results/chain_evidence_by_trait_method.tsv.gz')
        rs_keys = set(chains.loc[chains.rsid.eq('rs144204502'), 'variant_key'])
        special = all_rows.loc[all_rows.variant_key.isin(rs_keys)].head(2)
        rows = pd.concat([rows, special]).drop_duplicates(['method', 'cell', 'variant_key', 'selected_motif_id'])
        variants = read(prepared / 'variants.tsv.gz').set_index('variant_key')
        index = {k: i for i, k in enumerate(variants.index)}
        seq = np.load(prepared / 'sequences.npy')
        controls = read(prepared / 'controls.tsv.gz')
        targets = read(prepared / 'targets.tsv.gz').set_index(['method', 'variant_key'])
        pwms = load_pwms(PFMS, set(rows.selected_motif_id))
        for row in rows.itertuples():
            target = targets.loc[(row.method, row.variant_key)]
            pool = controls.loc[controls.method.eq(row.method) & controls.stratum.eq(target.stratum)
                & controls.score_status.eq('scored') & controls.gc_bin.eq(int(target.gc_bin))]
            assert len(pool) == row.n_same_gc and pool.variant_key.is_unique
            keys = [row.variant_key] + pool.variant_key.tolist()
            # Recompute EVERY control for these fixed records via the independent scalar oracle.
            pwm = pwms[row.selected_motif_id]
            scores = {k: score_scalar(str(seq[index[k]]), variants.loc[k, 'alt'], pwm) for k in keys}
            scalar_count += len(keys)
            maximum = pwm.max(axis=1).sum()
            binding = {k: max(v[0], v[1]) / maximum for k, v in scores.items()}
            def hit(k):
                v = variants.loc[k]
                return bool(tracks[row.cell].contains(v.chrom, np.array([v.pos0, v.pos0 + scores[k][4]])).all())
            joint = hit(row.variant_key)
            bound = [k for k in pool.variant_key if abs(binding[k] - binding[row.variant_key]) <= .1 + 1e-12]
            matched = [k for k in bound if hit(k) == joint]
            assert len(bound) == row.binding_only_n and len(matched) == row.n_controls
            np.testing.assert_allclose(scores[row.variant_key][3], row.observed_modulation, atol=1e-10, rtol=0)
            vals = np.array([abs(scores[k][3]) for k in matched])
            if len(vals):
                exceed = int((vals >= abs(scores[row.variant_key][3]) - 1e-12).sum())
                assert exceed == row.tail_exceedances
                np.testing.assert_allclose((1 + exceed) / (1 + len(vals)), float(row.empirical_tail_rank), atol=1e-12)
                np.testing.assert_allclose(vals.mean(), float(row.background_mean), atol=1e-10)
            else:
                assert row.empirical_tail_rank == ''
            checked.append(dict(trait=trait, variant_key=row.variant_key, method=row.method,
                cell=row.cell, motif=row.selected_motif_id, n_controls=len(matched), n_scored=len(keys)))
    report = dict(status='passed', all_input_hashes_unchanged=True,
        independent_scalar_evaluations=scalar_count, records_checked=len(checked), records=checked)
    with (ROOT / 'results/summary/independent_audit.json').open('x') as handle:
        json.dump(report, handle, indent=2)
        handle.write('\n')
    print(json.dumps(report, indent=2), flush=True)


if __name__ == '__main__':
    main()
