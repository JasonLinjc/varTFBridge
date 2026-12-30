#!/usr/bin/env python3
"""Stage hash-verified Fi-NeMo BEDs and complete 29-trait S-LDSC task tables."""

import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import shutil

TRAITS = (
    'baso:baso baso_p:baso_p eo:eo eo_p:eo_p hct:hct hgb:hgb '
    'hlr:hlr hlr_p:hlr_p irf:irf lymph:lym lymph_p:lym_p mch:mch '
    'mchc:mchc mcv:mcv mono:mono mono_p:mono_p mpv:mpv mrv:mrv '
    'mscv:mscv neut:neut neut_p:neut_p pct:pct pdw:pdw plt:plt '
    'rbc:rbc rdw_cv:rdw_cv ret:ret ret_p:ret_p wbc:wbc'
).split()


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def write_tsv(path, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('input-dir', 'runs-root', 'run-dir', 'sumstats-dir'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--replicate', required=True)
    parser.add_argument('--cell', choices=('K562', 'GM12878'), default='K562')
    args = parser.parse_args()
    with (args.input_dir / 'manifest.tsv').open() as handle:
        manifest = list(csv.DictReader(handle, delimiter='\t'))
    assert len(manifest) == 2
    assert {r['annotation'] for r in manifest} == {'FPraw', 'FP10'}
    for row in manifest:
        assert row['cell'] == args.cell and row['stem'].startswith(args.replicate + '.')
        assert sha256(args.input_dir / (row['stem'] + '.bed3')) == row['sha256']
    references = []
    for pair in TRAITS:
        source, trait = pair.split(':')
        path = args.sumstats_dir / (source + '_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz')
        with gzip.open(path, 'rt') as handle:
            header = handle.readline().split()
            first = dict(zip(header, handle.readline().split()))
        assert {'SNP', 'A1', 'A2', 'Z', 'N'}.issubset(first)
        assert float(first['N']) == 408112, str(path)
        references.append((trait, path))
    assert len(references) == len({t for t, p in references}) == 29
    bed_dir = args.runs_root / 'beds' / args.replicate
    result_dir = args.runs_root / 'results' / (args.replicate + '_29traits_N408112')
    for path in (args.run_dir, bed_dir, result_dir):
        path.mkdir(parents=True, exist_ok=False)
    (args.run_dir / 'log').mkdir()
    annot_tasks, h2_tasks = [], []
    for row in manifest:
        stem, annotation = row['stem'], row['annotation']
        bed = bed_dir / (stem + '.bed3')
        shutil.copy2(args.input_dir / bed.name, bed)
        split_dir = args.runs_root / 'split_annot' / stem
        split_dir.mkdir(parents=True, exist_ok=False)
        shutil.copy2(bed, split_dir / (stem + '.hg38.bed'))
        for chrom in range(1, 23):
            annot_tasks.append(dict(task_id=len(annot_tasks), cell=args.cell,
                                    annotation=annotation, stem=stem, chromosome=chrom))
        for trait, path in references:
            h2_tasks.append(dict(task_id=len(h2_tasks), cell=args.cell, annotation=annotation,
                                 stem=stem, trait=trait, sumstats=str(path),
                                 expected_result=str(result_dir / (
                                     trait + '_baseline_plus_' + stem + '_ldsc.results'))))
    assert len(annot_tasks) == 44 and len(h2_tasks) == 58
    write_tsv(bed_dir / 'manifest.tsv', manifest)
    write_tsv(args.run_dir / 'annot_tasks.tsv', annot_tasks)
    write_tsv(args.run_dir / 'h2_tasks.tsv', h2_tasks)
    shutil.copy2(args.input_dir / 'source_qc.json', args.run_dir / 'source_qc.json')
    (args.run_dir / 'prepared.ok').write_text('2 annotations; 44 LD-score tasks; 58 regressions\n')


if __name__ == '__main__':
    main()
