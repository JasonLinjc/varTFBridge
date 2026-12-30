#!/usr/bin/env python3
"""All-pair within-chromosome LD for the expanded accessible SNP universe."""
import argparse
import json

import numpy as np
import pandas as pd

from genomewide_background_common import ROOT, SEED_BP, read, start, finish, reference, decode, interval_blocks, sha


def main(chrom, tile=1024):
    out = ROOT / 'ld' / f'chr{chrom}'
    if not start(out):
        return
    prep = ROOT / 'prepared' / f'chr{chrom}'
    record = json.loads((prep / 'COMPLETE.json').read_text())
    for name in ['variants.tsv.gz', 'inputs.json']:
        assert sha(prep / name) == record['outputs'][name]
    data = read(prep / 'variants.tsv.gz').sort_values(['pos0', 'variant_key']).reset_index(drop=True)
    prefix, n, width = reference(chrom)
    matrix = np.empty((len(data), n), dtype=np.float64)
    with open(prefix + '.bed', 'rb') as handle:
        assert handle.read(3) == b'\x6c\x1b\x01'
        for i, r in enumerate(data.itertuples()):
            handle.seek(3 + r.bim_index * width)
            x = decode(handle.read(width), n).astype(np.float64)
            missing = np.isnan(x)
            mean = float(np.nanmean(x))
            np.testing.assert_allclose(mean / 2, r.ld_a1_frequency_actual, atol=1e-7)
            x -= mean
            x[missing] = 0
            norm = np.linalg.norm(x)
            assert norm > 0
            matrix[i] = x / norm
    seeds = (data.pos0 // SEED_BP).to_numpy()
    count = int(seeds.max()) + 1
    maxima = np.zeros((count, count), dtype=np.float64)
    scalar_checks = 0
    for left in range(0, len(data), tile):
        a = matrix[left:left + tile]
        la = seeds[left:left + tile]
        for right in range(left, len(data), tile):
            b = matrix[right:right + tile]
            lb = seeds[right:right + tile]
            corr = a @ b.T
            assert np.isfinite(corr).all() and np.abs(corr).max() < 1.0001
            if left == right:
                np.testing.assert_allclose(np.diag(corr), 1, atol=1e-4)
            # Float64 scalar oracle on deterministic tile endpoints.
            for ai, bi in [(0, len(b) - 1), (len(a) - 1, 0)]:
                oracle = np.dot(a[ai].astype(float), b[bi].astype(float))
                np.testing.assert_allclose(corr[ai, bi], oracle, atol=2e-6, rtol=0)
                scalar_checks += 1
            square = corr * corr
            for sa in np.unique(la):
                rows = square[la == sa]
                for sb in np.unique(lb):
                    value = rows[:, lb == sb].max()
                    maxima[sa, sb] = max(maxima[sa, sb], value)
                    maxima[sb, sa] = maxima[sa, sb]
        print('LD progress', chrom, min(left + tile, len(data)), '/', len(data), flush=True)
    del matrix
    blocks, assignments, diagnostics = [], data[['variant_key', 'rsid', 'chrom', 'pos0']].copy(), {}
    for threshold in [.1, .2]:
        labels = interval_blocks(maxima, threshold)
        cross = labels[:, None] != labels[None, :]
        residual = float(maxima[cross].max()) if cross.any() else 0.
        assert residual < threshold + 1e-6
        names = {}
        for label in np.unique(labels):
            bins = np.flatnonzero(labels == label)
            begin, end = int(bins.min()) * SEED_BP, (int(bins.max()) + 1) * SEED_BP
            unit = f'GW_chr{chrom}_{begin}_{end}_r2{threshold}'
            names[label] = unit
            nvariants = int((labels[seeds] == label).sum())
            blocks.append(dict(chrom=chrom, threshold=threshold, unit_id=unit, start=begin, end=end,
                               variants=nvariants, wide_over_10Mb=end - begin > 10000000))
        assignments[f'unit_r2_{threshold}'] = [names[x] for x in labels[seeds]]
        diagnostics[str(threshold)] = dict(occupied_units=int(len(set(labels[seeds]))),
            max_cross_unit_r2=residual, all_interseed_pairs_evaluated=True)
    assignments.to_csv(out / 'variant_units.tsv.gz', sep='\t', index=False)
    pd.DataFrame(blocks).to_csv(out / 'blocks.tsv', sep='\t', index=False)
    np.save(out / 'seed_pair_max_r2.npy', maxima)
    finish(out, chrom=chrom, variants=len(data), n_reference=n, scalar_checks=scalar_checks,
           thresholds=diagnostics, genotype_exported=False, imputation='variant_mean',
           prep_checkpoint_sha256=sha(prep / 'COMPLETE.json'))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--chrom', type=int, required=True, choices=range(1, 23))
    p.add_argument('--tile', type=int, default=1024)
    args = p.parse_args()
    main(args.chrom, args.tile)
