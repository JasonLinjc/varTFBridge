#!/usr/bin/env python3
"""Compare raw and FP10 K562 Fi-NeMo/FOODIE against the same ChIP reference."""

import argparse
import csv
import json
from pathlib import Path
import tempfile

import numpy as np

from compare_k562_fp10_chip_overlap import (
    prepare_bed, prepare_blocks, intersect, counts_by_block, summarize,
    sha256, write_csv, jackknife_se,
)


def read_csv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cell', choices=('K562', 'GM12878'), default='K562')
    parser.add_argument('--cbp-dir', type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    cbp = args.cbp_dir or root / 'results/ChromBPNet_FiNeMo_K562_20260908/overlap'
    existing = root / f'results/ENCODE_current_20260907_FP10_overlap/{args.cell}'
    p1 = json.loads((cbp / 'provenance.json').read_text())
    p2 = json.loads((existing / 'provenance.json').read_text())
    for key in ('background_sha256', 'chip_sha256', 'block_sha256'):
        assert p1[key] == p2[key], f'Mismatched reference: {key}'
    records, blocks_by_key, comparisons = [], {}, []
    for label, path in (('ChromBPNet + Fi-NeMo', cbp), ('New FOODIE', existing)):
        for r in read_csv(path / 'summary.csv'):
            if r['method'] != label:
                continue
            width = r.get('annotation', 'FP10')
            records.append(dict(method=label, annotation=width,
                                **{k: float(r[k]) for k in (
                                    'snps_in_annotation', 'snps_in_annotation_and_chip',
                                    'chip_overlap_percent', 'excess_overlap',
                                    'jackknife_se', 'ci95_low', 'ci95_high', 'autosomal_bp')}))
        for r in read_csv(path / 'block_counts.csv'):
            if label == 'New FOODIE' and r['method'] != label:
                continue
            width = r.get('annotation', 'FP10')
            blocks_by_key.setdefault((label, width), []).append(r)
    background = Path(p1['background'])
    chip = Path(p1['chip'])
    raw = root / f'data/FOODIE_latest_260818/PanCell21_NDR_FP/footprints/{args.cell}_NDR_Called_Footprints.bed'
    assert sha256(background) == p1['background_sha256']
    assert sha256(chip) == p1['chip_sha256']
    block_dir = root / 'LDSC_20260202/data/ChIP_related/jackknife_200blocks_hg38'
    with tempfile.TemporaryDirectory(prefix='foodie_raw_current_chip_') as temp:
        work = Path(temp)
        print('Calculating raw FOODIE with the matched September 7 ChIP reference...', flush=True)
        blocks = prepare_blocks(block_dir, work)
        bg, _, _ = prepare_bed(background, work, 'background', merge=False)
        bg = intersect(bg, blocks, work / 'bg.blocks.bed')
        chip_union, _, _ = prepare_bed(chip, work, 'chip')
        raw_union, _, bp = prepare_bed(raw, work, 'foodie_raw')
        a_bed = intersect(bg, raw_union, work / 'foodie.snps.bed')
        ab_bed = intersect(a_bed, chip_union, work / 'foodie.joint.bed')
        b_bed = intersect(bg, chip_union, work / 'chip.snps.bed')
        n, a, b, ab = [counts_by_block(blocks, path, work)
                       for path in (bg, a_bed, b_bed, ab_bed)]
        result, loo = summarize(n, a, b, ab)
        records.append(dict(method='New FOODIE', annotation='FPraw',
                            **{k: result[k] for k in records[0] if k not in (
                                'method', 'annotation', 'autosomal_bp')}, autosomal_bp=bp))
        blocks_by_key[('New FOODIE', 'FPraw')] = [dict(block=i, N=int(n[i]),
            A=int(a[i]), B=int(b[i]), AB=int(ab[i]), leave_one_out_excess_overlap=loo[i])
            for i in range(200)]
    for width in ('FPraw', 'FP10'):
        first, second = [sorted(blocks_by_key[(m, width)], key=lambda r: int(r['block']))
                         for m in ('New FOODIE', 'ChromBPNet + Fi-NeMo')]
        assert len(first) == len(second) == 200
        for x, y in zip(first, second):
            assert all(int(x[k]) == int(y[k]) for k in ('block', 'N', 'B'))
        delta_loo = np.array([float(x['leave_one_out_excess_overlap']) -
                              float(y['leave_one_out_excess_overlap']) for x, y in zip(first, second)])
        e = {r['method']: r['excess_overlap'] for r in records if r['annotation'] == width}
        delta = e['New FOODIE'] - e['ChromBPNet + Fi-NeMo']
        se = jackknife_se(delta_loo)
        comparisons.append(dict(annotation=width, contrast='FOODIE minus ChromBPNet + Fi-NeMo',
                                 difference=delta, paired_jackknife_se=se,
                                 ci95_low=delta - 1.96 * se, ci95_high=delta + 1.96 * se,
                                 relative_increase_percent=100 * delta / e['ChromBPNet + Fi-NeMo']))
    output = cbp.parent / 'foodie_comparison'
    output.mkdir(exist_ok=False)
    write_csv(output / 'summary.csv', records)
    write_csv(output / 'paired_differences.csv', comparisons)
    all_blocks = [{**r, 'method': method, 'annotation': width}
                  for (method, width), rows in blocks_by_key.items() for r in rows]
    # Retain a common schema despite the previous FP10 file's method field.
    write_csv(output / 'block_counts.csv', [{k: r[k] for k in (
        'method', 'annotation', 'block', 'N', 'A', 'B', 'AB',
        'leave_one_out_excess_overlap')} for r in all_blocks])
    (output / 'provenance.json').write_text(json.dumps(dict(
        matched_reference=p1, foodie_raw=str(raw), foodie_raw_sha256=sha256(raw),
        foodie_fp10_provenance=p2, script_sha256=sha256(Path(__file__))), indent=2) + '\n')
    print(json.dumps(dict(results=records, comparisons=comparisons), indent=2))


if __name__ == '__main__':
    main()
