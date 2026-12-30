#!/usr/bin/env python3
"""Validate existing GM12878 ATAC assets and split peaks for contribution scoring."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1048576), b''):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base', type=Path, required=True)
    parser.add_argument('--run-dir', type=Path, required=True)
    parser.add_argument('--shards', type=int, default=10)
    args = parser.parse_args()
    training = json.loads((args.base / 'logs/chrombpnet.args.json').read_text())
    assert training['data_type'] == 'ATAC'
    assert 'GM12878' in training['input_bam_file']
    assert training['inputlen'] == 2114 and training['outputlen'] == 1000
    genome = Path(training['genome'])
    chrom_sizes = Path(training['chrom_sizes'])
    peaks = args.base / 'auxiliary/filtered.peaks.bed'
    model = args.base / 'models/chrombpnet_nobias.h5'
    motifs = args.base / 'auxiliary/interpret_subsample/modisco_results_profile_scores.h5'
    for path in (genome, chrom_sizes, peaks, model, motifs):
        assert path.is_file() and path.stat().st_size > 0, str(path)
    sizes = {f[0]: int(f[1]) for f in (line.split() for line in chrom_sizes.read_text().splitlines())}
    lines = peaks.read_text().splitlines()
    for number, line in enumerate(lines, 1):
        f = line.split()
        assert len(f) == 10, (number, 'expected narrowPeak')
        chrom, start, end, summit = f[0], int(f[1]), int(f[2]), int(f[9])
        assert chrom in sizes and 0 <= start < end <= sizes[chrom], number
        assert 0 <= summit < end - start, number
        center = start + summit
        assert 1057 <= center <= sizes[chrom] - 1057, (number, 'model window crosses boundary')
    assert len(lines) >= args.shards > 0
    args.run_dir.mkdir(parents=True, exist_ok=False)
    for name in ('shards', 'log', 'provenance'):
        (args.run_dir / name).mkdir()
    counts = []
    for i in range(args.shards):
        lo, hi = i * len(lines) // args.shards, (i + 1) * len(lines) // args.shards
        (args.run_dir / 'shards' / f'peaks.{i:02d}').write_text('\n'.join(lines[lo:hi]) + '\n')
        counts.append(hi - lo)
    for relative in ('logs/chrombpnet.args.json', 'evaluation/chrombpnet_metrics.json',
                     'evaluation/bias_metrics.json'):
        shutil.copy2(args.base / relative, args.run_dir / 'provenance' / Path(relative).name)
    metadata = dict(cell='GM12878', assay='ATAC', genome_build='hg38',
        input_peak_count=len(lines), shard_counts=counts, source_model=str(model),
        motif_source=str(motifs), genome=str(genome), genome_size=genome.stat().st_size,
        input_sha256={str(p): sha256(p) for p in (peaks, model, motifs, chrom_sizes)},
        region_width=1000, contribution_head='profile', cwm_trim_threshold=0.3,
        global_lambda=0.7, batch_size=2000, report_recall=False,
        patterns='all positive and negative motifs', training=False)
    (args.run_dir / 'provenance/inputs.json').write_text(json.dumps(metadata, indent=2) + '\n')
    (args.run_dir / 'prepared.ok').write_text(f'{len(lines)} peaks in {args.shards} shards\n')
    print(json.dumps(metadata, indent=2))


if __name__ == '__main__':
    main()
