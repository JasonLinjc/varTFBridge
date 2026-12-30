#!/usr/bin/env python3
"""Freeze autosomal raw and +/-10 bp unions of deduplicated Fi-NeMo BED hits."""

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def union(intervals):
    merged = []
    for chrom, start, end in sorted(intervals):
        if merged and chrom == merged[-1][0] and start <= merged[-1][2]:
            merged[-1][2] = max(end, merged[-1][2])
        else:
            merged.append([chrom, start, end])
    return merged


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--chrom-sizes', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--replicate', default='CBPFINEMO20260908')
    parser.add_argument('--cell', choices=('K562', 'GM12878'), default='K562')
    args = parser.parse_args()
    sizes = {f[0]: int(f[1]) for f in
             (line.split() for line in args.chrom_sizes.read_text().splitlines())}
    autosomes = {f'chr{i}' for i in range(1, 23)}
    intervals, chromosomes, patterns = [], Counter(), Counter()
    with args.source.open() as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith(('#', 'track ', 'browser ')):
                continue
            fields = line.split()
            if len(fields) < 6:
                raise ValueError(f'Expected BED6 at line {number}')
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            if chrom not in sizes or not 0 <= start < end <= sizes[chrom]:
                raise ValueError(f'Invalid hg38 interval at line {number}')
            chromosomes[chrom] += 1
            patterns[fields[3].split('.')[0]] += 1
            if chrom in autosomes:
                intervals.append((chrom, start, end))
    if not intervals:
        raise ValueError('No autosomal hits')
    args.output_dir.mkdir(parents=True, exist_ok=False)
    rows = []
    for extension, annotation in ((0, 'FPraw'), (10, 'FP10')):
        merged = union((c, max(0, s - extension), min(sizes[c], e + extension))
                       for c, s, e in intervals)
        stem = f'{args.replicate}.{args.cell}.ChromBPNetFiNeMo.{annotation}.hg38'
        path = args.output_dir / f'{stem}.bed3'
        with path.open('w') as handle:
            for c, s, e in merged:
                handle.write(f'{c}\t{s}\t{e}\n')
        bp = sum(e - s for c, s, e in merged)
        rows.append(dict(cell=args.cell, cell_slug=args.cell, annotation=annotation,
                         stem=stem, source_file=str(args.source.resolve()),
                         source_intervals=sum(chromosomes.values()),
                         source_autosomal_intervals=len(intervals),
                         output_intervals=len(merged), output_bp=bp,
                         autosomal_bp=bp, sha256=sha256(path),
                         source_sha256=sha256(args.source),
                         extension_each_side_bp=extension))
    with (args.output_dir / 'manifest.tsv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter='\t',
                                lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    qc = dict(source=str(args.source.resolve()), source_sha256=sha256(args.source),
              chrom_sizes_sha256=sha256(args.chrom_sizes),
              chromosome_counts=dict(chromosomes), pattern_counts=dict(patterns),
              retained_patterns='all positive and negative patterns',
              retained_chromosomes='chr1-22', coordinate_convention='BED 0-based half-open',
              method='ChromBPNet contribution-based Fi-NeMo motif hits; not cleavage footprints')
    (args.output_dir / 'source_qc.json').write_text(json.dumps(qc, indent=2) + '\n')
    print(json.dumps(rows, indent=2))


if __name__ == '__main__':
    main()
