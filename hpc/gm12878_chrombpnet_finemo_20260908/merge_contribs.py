#!/usr/bin/env python3
"""Merge contribution shards in row order after validating HDF5/BED alignment."""
import argparse
from pathlib import Path
import h5py
import hdf5plugin  # noqa: F401

DATASETS = ('raw/seq', 'shap/seq', 'projected_shap/seq')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-dir', type=Path, required=True)
    parser.add_argument('--shards', type=int, default=10)
    args = parser.parse_args()
    paths, counts, expected_specs = [], [], None
    for i in range(args.shards):
        prefix = args.run_dir / 'shards' / f'contrib.{i:02d}'
        path = Path(str(prefix) + '.profile_scores.h5')
        bed = Path(str(prefix) + '.interpreted_regions.bed')
        with h5py.File(path, 'r') as handle:
            count = handle[DATASETS[0]].shape[0]
            specs = {d: (handle[d].shape[1:], handle[d].dtype) for d in DATASETS}
            assert all(handle[d].shape[0] == count for d in DATASETS)
            if expected_specs is None:
                expected_specs = specs
            assert specs == expected_specs, str(path)
        with bed.open() as handle:
            assert sum(1 for _ in handle) == count, str(bed)
        with (args.run_dir / 'shards' / f'peaks.{i:02d}').open() as handle:
            assert sum(1 for _ in handle) == count, 'Unexpected dropped input peaks'
        paths.append((path, bed))
        counts.append(count)
    total = sum(counts)
    out_h5 = args.run_dir / 'full_peaks.profile_scores.h5'
    out_bed = args.run_dir / 'full_peaks.interpreted_regions.bed'
    with h5py.File(out_h5, 'x') as output, out_bed.open('x') as bed_output:
        for d, (shape, dtype) in expected_specs.items():
            output.create_dataset(d, (total, *shape), dtype=dtype,
                                  compression='gzip', compression_opts=1)
        offset = 0
        for (path, bed), count in zip(paths, counts):
            with h5py.File(path, 'r') as handle:
                for lo in range(0, count, 512):
                    hi = min(lo + 512, count)
                    for d in DATASETS:
                        output[d][offset + lo:offset + hi] = handle[d][lo:hi]
            with bed.open() as handle:
                for line in handle:
                    bed_output.write(line)
            offset += count
            print(f'Merged {path.name}: {offset}/{total}', flush=True)
    assert offset == total
    print(f'MERGE_OK: {total} regions', flush=True)


if __name__ == '__main__':
    main()
