#!/usr/bin/env python3
"""Validate and stage six FootTrack annotations for the 29-trait blood panel."""

import argparse
import csv
import gzip
import hashlib
import json
import shutil
import subprocess
from pathlib import Path


TRAITS = (
    'baso:baso baso_p:baso_p eo:eo eo_p:eo_p hct:hct hgb:hgb '
    'hlr:hlr hlr_p:hlr_p irf:irf lymph:lym lymph_p:lym_p mch:mch '
    'mchc:mchc mcv:mcv mono:mono mono_p:mono_p mpv:mpv mrv:mrv '
    'mscv:mscv neut:neut neut_p:neut_p pct:pct pdw:pdw plt:plt '
    'rbc:rbc rdw_cv:rdw_cv ret:ret ret_p:ret_p wbc:wbc'
).split()
SOURCES = {
    'HepG2': 'results/HepG2/merged_footprints/HepG2.FootTrack_bound_union.bed',
    'K562': 'results/K562/merged_footprints/K562.FootTrack_bound_union.bed',
    'HepG2_K562': 'results/merged/HepG2_K562.FootTrack_bound_union.bed',
}


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def write_tsv(path, fields, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t',
                                lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('source-root', 'runs-root', 'run-dir', 'sumstats-dir',
                 'chrom-sizes', 'bedtools'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--replicate', required=True)
    args = parser.parse_args()
    sizes = {f[0]: int(f[1]) for f in
             (line.split() for line in args.chrom_sizes.read_text().splitlines())}
    references = []
    for pair in TRAITS:
        source_name, trait = pair.split(':')
        path = args.sumstats_dir / (
            source_name + '_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz'
        )
        with gzip.open(path, 'rt') as handle:
            fields = handle.readline().split()
            first = dict(zip(fields, handle.readline().split()))
        if not {'SNP', 'A1', 'A2', 'Z', 'N'}.issubset(first):
            raise ValueError('Missing required sumstats fields: ' + str(path))
        if float(first['N']) != 408112:
            raise ValueError('Unexpected sample size: ' + str(path))
        references.append((trait, path))
    assert len(references) == len({t for t, p in references}) == 29
    # Fail before writing if any of the three requested source files is absent.
    for relative in SOURCES.values():
        if not (args.source_root / relative).is_file():
            raise FileNotFoundError(args.source_root / relative)
    bed_dir = args.runs_root / 'beds' / args.replicate
    bed_dir.mkdir(parents=True, exist_ok=False)
    args.run_dir.mkdir(parents=True, exist_ok=False)
    (args.run_dir / 'log').mkdir()
    result_dir = args.runs_root / 'results' / (args.replicate + '_29traits_N408112')
    result_dir.mkdir(parents=True, exist_ok=False)
    manifest, tasks, annot_tasks, qc = [], [], [], {}
    for cell, relative in SOURCES.items():
        source = args.source_root / relative
        normalized = bed_dir / (cell + '.input.bed3')
        count, chromosome_counts = 0, {}
        with source.open() as handle, normalized.open('w') as out:
            for line_number, line in enumerate(handle, 1):
                if not line.strip() or line.startswith(('#', 'track ', 'browser ')):
                    continue
                fields = line.split()
                if len(fields) < 3:
                    raise ValueError((source, line_number, 'fewer than 3 columns'))
                chrom, start, end = fields[0], int(fields[1]), int(fields[2])
                if chrom not in sizes or not 0 <= start < end <= sizes[chrom]:
                    raise ValueError((source, line_number, 'invalid hg38 interval'))
                out.write('{}\t{}\t{}\n'.format(chrom, start, end))
                count += 1
                chromosome_counts[chrom] = chromosome_counts.get(chrom, 0) + 1
        sorted_bed = bed_dir / (cell + '.sorted.bed3')
        with sorted_bed.open('w') as out:
            subprocess.run([str(args.bedtools), 'sort', '-i', str(normalized),
                            '-g', str(args.chrom_sizes)], stdout=out, check=True)
        qc[cell] = {'source_file': str(source), 'source_sha256': sha256(source),
                    'input_intervals': count, 'chromosome_counts': chromosome_counts}
        for extension in (0, 10):
            annotation = 'FPraw' if extension == 0 else 'FP10'
            stem = '{}.{}.FootTrack.{}.hg38'.format(args.replicate, cell, annotation)
            bed = bed_dir / (stem + '.bed3')
            merge_input = sorted_bed
            if extension:
                slopped = bed_dir / (cell + '.slopped10.bed3')
                with slopped.open('w') as out:
                    subprocess.run([str(args.bedtools), 'slop', '-i', str(sorted_bed),
                                    '-g', str(args.chrom_sizes), '-b', '10'],
                                   stdout=out, check=True)
                merge_input = slopped
            with bed.open('w') as out:
                subprocess.run([str(args.bedtools), 'merge', '-i', str(merge_input)],
                               stdout=out, check=True)
            output_intervals = output_bp = autosomal_bp = 0
            with bed.open() as handle:
                for line in handle:
                    chrom, start, end = line.split()
                    length = int(end) - int(start)
                    output_intervals += 1
                    output_bp += length
                    if chrom in {'chr' + str(c) for c in range(1, 23)}:
                        autosomal_bp += length
            if output_intervals < 100 or autosomal_bp == 0:
                raise ValueError('Empty/sparse annotation: ' + stem)
            # Stage once before chromosome arrays can read the shared BED.
            annot_dir = args.runs_root / 'split_annot' / stem
            annot_dir.mkdir(parents=True, exist_ok=False)
            shutil.copy2(bed, annot_dir / (stem + '.hg38.bed'))
            manifest.append(dict(cell=cell, cell_slug=cell, annotation=annotation,
                                 stem=stem, source_file=str(source),
                                 source_intervals=count, output_intervals=output_intervals,
                                 output_bp=output_bp, autosomal_bp=autosomal_bp,
                                 sha256=sha256(bed), source_sha256=qc[cell]['source_sha256'],
                                 extension_each_side_bp=extension))
            for chrom in range(1, 23):
                annot_tasks.append(dict(task_id=len(annot_tasks), cell=cell,
                                        annotation=annotation, stem=stem, chromosome=chrom))
            for trait, path in references:
                tasks.append(dict(task_id=len(tasks), cell=cell, annotation=annotation,
                                  stem=stem, trait=trait, sumstats=str(path),
                                  expected_result=str(result_dir / (
                                      trait + '_baseline_plus_' + stem + '_ldsc.results'))))
    assert len(manifest) == 6 and len(annot_tasks) == 132 and len(tasks) == 174
    write_tsv(bed_dir / 'manifest.tsv', list(manifest[0]), manifest)
    write_tsv(args.run_dir / 'annot_tasks.tsv', list(annot_tasks[0]), annot_tasks)
    write_tsv(args.run_dir / 'h2_tasks.tsv', list(tasks[0]), tasks)
    (args.run_dir / 'source_qc.json').write_text(json.dumps(qc, indent=2) + '\n')
    (args.run_dir / 'prepared.ok').write_text('6 annotations; 132 chromosomes; 174 regressions\n')
    for row in manifest:
        print('{} {}: {:,} intervals; {:,} bp; {:,} autosomal bp'.format(
            row['cell'], row['annotation'], row['output_intervals'],
            row['output_bp'], row['autosomal_bp']), flush=True)


if __name__ == '__main__':
    main()
