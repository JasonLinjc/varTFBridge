#!/usr/bin/env python3
"""Join complete matched-width 29-trait S-LDSC estimates without assuming independence."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median

TRAITS = set(('baso baso_p eo eo_p hct hgb hlr hlr_p irf lym lym_p mch '
              'mchc mcv mono mono_p mpv mrv mscv neut neut_p pct pdw plt '
              'rbc rdw_cv ret ret_p wbc').split())
METRICS = ('Prop._SNPs', 'Prop._h2', 'Prop._h2_std_error', 'Enrichment',
           'Enrichment_std_error', 'Enrichment_p', 'Coefficient',
           'Coefficient_std_error', 'Coefficient_z-score')


def load(path, selected):
    records = {}
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if row['cell'] != 'GM12878' or row['annotation'] not in selected:
                continue
            key = (row['annotation'], row['trait'])
            if key in records:
                raise ValueError(f'Duplicate key {key} in {path}')
            for metric in METRICS:
                if not math.isfinite(float(row[metric])):
                    raise ValueError(f'Non-finite {metric}: {key}')
            records[key] = row
    for width in selected:
        if {trait for annotation, trait in records if annotation == width} != TRAITS:
            raise ValueError(f'Incomplete 29-trait panel: {path}, {width}')
    return records


def write_tsv(path, rows):
    with path.open('x', newline='') as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('chrombpnet', 'foodie-raw', 'foodie-fp10', 'output-dir'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    cbp = load(args.chrombpnet, ('FPraw', 'FP10'))
    foodie = {**load(args.foodie_raw, ('FPraw',)), **load(args.foodie_fp10, ('FP10',))}
    assert len(cbp) == len(foodie) == 58 and set(cbp) == set(foodie)
    joined, long_rows, summaries = [], [], []
    for key in sorted(cbp):
        width, trait = key
        c, f = cbp[key], foodie[key]
        row = dict(cell='GM12878', annotation=width, trait=trait)
        for method, source in (('ChromBPNet_FiNeMo', c), ('FOODIE', f)):
            row.update({method + '_' + m: source[m] for m in METRICS})
            long_rows.append(dict(method=method, **source))
        row['enrichment_difference_FOODIE_minus_ChromBPNet'] = float(f['Enrichment']) - float(c['Enrichment'])
        row['prop_h2_difference_FOODIE_minus_ChromBPNet'] = float(f['Prop._h2']) - float(c['Prop._h2'])
        joined.append(row)
    for width in ('FPraw', 'FP10'):
        for method, source in (('ChromBPNet_FiNeMo', cbp), ('FOODIE', foodie)):
            rows = [r for (a, _), r in source.items() if a == width]
            summaries.append(dict(annotation=width, method=method, n_traits=len(rows),
                median_enrichment=median(float(r['Enrichment']) for r in rows),
                median_prop_h2=median(float(r['Prop._h2']) for r in rows),
                nominal_enrichment_p_lt_0_05=sum(float(r['Enrichment_p']) < .05 for r in rows)))
    args.output_dir.mkdir(parents=True, exist_ok=False)
    write_tsv(args.output_dir / 'trait_comparison.tsv', joined)
    write_tsv(args.output_dir / 'all_estimates.tsv', long_rows)
    write_tsv(args.output_dir / 'descriptive_summary.tsv', summaries)
    metadata = dict(inputs={str(p): hashlib.sha256(p.read_bytes()).hexdigest()
                           for p in (args.chrombpnet, args.foodie_raw, args.foodie_fp10)},
                    rows=58, method_trait_rows=116, expected_N=408112,
                    warning='Point-estimate differences only: method covariance is unavailable. '
                    'Nominal p counts are not multiple-testing corrected; traits are correlated.')
    (args.output_dir / 'provenance.json').write_text(json.dumps(metadata, indent=2) + '\n')
    print(json.dumps(summaries, indent=2))


if __name__ == '__main__':
    main()
