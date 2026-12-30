#!/usr/bin/env python3
"""Evaluate frozen Fi-NeMo annotations using the established SNP-overlap estimator."""

import argparse
import csv
import json
from pathlib import Path
import tempfile

from compare_k562_fp10_chip_overlap import (
    prepare_bed, prepare_blocks, intersect, counts_by_block, summarize,
    sha256, write_csv, jackknife_se,
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--cell', choices=('K562', 'GM12878'), default='K562')
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    root = args.root.resolve()
    previous = json.loads((root / f'results/ENCODE_current_20260907_FP10_overlap/{args.cell}/provenance.json').read_text())
    chip = Path(previous['chip'])
    ref_manifest = Path(previous['reference_manifest'])
    if sha256(chip) != previous['chip_sha256']:
        raise ValueError('ChIP reference hash mismatch')
    background = root / 'LDSC_20260202/data/ChIP_related/all.bg.SNPs.hg38.baseline.v1.1.bed.sorted'
    block_dir = root / 'LDSC_20260202/data/ChIP_related/jackknife_200blocks_hg38'
    manifest = args.input_dir / 'manifest.tsv'
    with manifest.open() as handle:
        annotations = list(csv.DictReader(handle, delimiter='\t'))
    for row in annotations:
        if row['cell'] != args.cell:
            raise ValueError('Cell mismatch')
        if sha256(args.input_dir / (row['stem'] + '.bed3')) != row['sha256']:
            raise ValueError('Annotation hash mismatch')
    args.output_dir.mkdir(parents=True, exist_ok=False)
    rows, block_rows, estimates = [], [], {}
    with tempfile.TemporaryDirectory(prefix='cbp_finemo_overlap_') as temp:
        work = Path(temp)
        print(f'Preparing background, blocks and {args.cell} ChIP union...', flush=True)
        blocks = prepare_blocks(block_dir, work)
        bg, input_records, _ = prepare_bed(background, work, 'background', merge=False)
        bg = intersect(bg, blocks, work / 'background.in_blocks.bed')
        chip_union, _, _ = prepare_bed(chip, work, 'chip')
        n = counts_by_block(blocks, bg, work)
        b = counts_by_block(blocks, intersect(bg, chip_union, work / 'chip.snps.bed'), work)
        for annotation in annotations:
            label = annotation['annotation']
            bed, intervals, bp = prepare_bed(
                args.input_dir / (annotation['stem'] + '.bed3'), work, label)
            snps = intersect(bg, bed, work / f'{label}.snps.bed')
            joint = intersect(snps, chip_union, work / f'{label}.joint.bed')
            a, ab = (counts_by_block(blocks, path, work) for path in (snps, joint))
            result, loo = summarize(n, a, b, ab)
            result.update(method='ChromBPNet + Fi-NeMo', annotation=label,
                          extension_each_side_bp=int(annotation['extension_each_side_bp']),
                          merged_autosomal_intervals=intervals, autosomal_bp=bp)
            rows.append(result)
            estimates[label] = loo
            for i in range(200):
                block_rows.append(dict(annotation=label, block=i, N=int(n[i]),
                                       A=int(a[i]), B=int(b[i]), AB=int(ab[i]),
                                       leave_one_out_excess_overlap=float(loo[i])))
            print(json.dumps(result), flush=True)
    write_csv(args.output_dir / 'summary.csv', rows)
    write_csv(args.output_dir / 'block_counts.csv', block_rows)
    delta = rows[1]['excess_overlap'] - rows[0]['excess_overlap']
    se = jackknife_se(estimates['FP10'] - estimates['FPraw'])
    write_csv(args.output_dir / 'paired_difference.csv', [dict(
        contrast='FP10 minus FPraw', excess_overlap_difference=delta,
        paired_jackknife_se=se, ci95_low=delta - 1.96 * se, ci95_high=delta + 1.96 * se)])
    provenance = dict(annotations=annotations, annotation_manifest_sha256=sha256(manifest),
                      background=str(background), background_sha256=sha256(background),
                      chip=str(chip), chip_sha256=sha256(chip),
                      reference_manifest_sha256=sha256(ref_manifest),
                      block_sha256={p.name: sha256(p) for p in sorted(block_dir.glob('*.bed'))},
                      background_snps_outside_blocks=int(input_records - n.sum()),
                      duplicate_coordinate_policy='retain distinct SNP records',
                      statistic='AB*N/(A*B), pooled; 200-block delete-one jackknife',
                      reference_snapshot='2026-09-07',
                      limitations='Genome-SNP background, not accessibility-matched; TF-union not TF-specific.')
    (args.output_dir / 'provenance.json').write_text(json.dumps(provenance, indent=2) + '\n')


if __name__ == '__main__':
    main()
