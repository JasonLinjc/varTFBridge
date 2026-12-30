"""Join version-labelled K562 transcript expression to local GTF and CAGE."""
import argparse
import csv
import hashlib
import json
import re
from pathlib import Path


GENE_VARIANTS = {
    'TK1': ('rs144204502', 'chr17', 78187152),
    'AFMID': ('rs144204502', 'chr17', 78187152),
    'TNPO1': ('rs34651', 'chr5', 72848178),
    'FCHO2': ('rs34651', 'chr5', 72848178),
}


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as handle:
        for chunk in iter(lambda: handle.read(2**20), b''):
            h.update(chunk)
    return h.hexdigest()


def write(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, 'w') as handle:
        w = csv.DictWriter(handle, keys, delimiter='\t')
        w.writeheader()
        w.writerows(rows)


def main(args):
    args.out.mkdir(parents=True, exist_ok=True)
    transcripts, features, expression, sources = {}, [], {}, [args.gtf]
    for rep in ['rep1', 'rep2']:
        path = args.rna / f'K562.{rep}.transcripts.tsv'
        sources.append(path)
        for r in csv.DictReader(path.open(), delimiter='\t'):
            if r['gene_name'] in GENE_VARIANTS:
                key = r['transcript_id'].split('.')[0]
                row = expression.setdefault(key, {'gene': r['gene_name']})
                row[rep + '_TPM'] = float(r['tpm'])
                row[rep + '_transcript_id'] = r['transcript_id']
    with args.gtf.open() as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.rstrip().split('\t')
            if fields[2] not in ['transcript', 'exon', 'UTR', 'CDS']:
                continue
            at = dict(re.findall(r'(\w+) "([^"]+)"', fields[8]))
            gene = at.get('gene_name')
            if gene not in GENE_VARIANTS:
                continue
            tid = at.get('transcript_id')
            start, end = int(fields[3]) - 1, int(fields[4])
            rs, chrom, pos = GENE_VARIANTS[gene]
            row = dict(gene=gene, transcript_id=tid, transcript_type=at.get('transcript_type'),
                       chrom=fields[0], start0=start, end0=end, strand=fields[6], rsid=rs)
            if fields[2] == 'transcript':
                tss = start if fields[6] == '+' else end - 1
                row.update(tss0=tss, distance_in_transcription_direction=(pos - 1 - tss) * (1 if fields[6] == '+' else -1),
                           tags=';'.join(re.findall(r'tag "([^"]+)"', fields[8])))
                transcripts[tid.split('.')[0]] = row
            elif chrom == fields[0] and start <= pos - 1 < end:
                features.append(dict(row, feature=fields[2]))
    all_rows = []
    for tid in sorted(set(transcripts) | set(expression)):
        row = dict(transcripts.get(tid, {}), **expression.get(tid, {}), stable_transcript_id=tid)
        quantified = tid in expression
        row['expression_status'] = 'measured' if quantified else 'not_in_quantification_NA_not_zero'
        row['version_match'] = ('exact' if quantified and all(row.get(rep + '_transcript_id') == row.get('transcript_id') for rep in ['rep1','rep2']) else
                                'stable_id_only_version_difference' if quantified and tid in transcripts else 'missing_annotation_or_quantification')
        row['variant_features'] = ';'.join(sorted({r['feature'] for r in features if r['transcript_id'].split('.')[0] == tid}))
        all_rows.append(row)
    write(args.out/'transcript_context.tsv', all_rows)
    write(args.out/'variant_transcript_features.tsv', features)
    libraries = list(csv.DictReader((args.cage/'build/library_sizes.tsv').open(), delimiter='\t'))
    sizes = {int(r['replicate']): int(r['library_tags']) for r in libraries if r['cell'] == 'K562'}
    peaks = {}
    for rep in [1, 2, 3]:
        path = args.cage/f'build/K562.rep{rep}.peak_counts.bed'
        sources.append(path)
        for line in path.open():
            f = line.rstrip().split('\t')
            chrom, start, end = f[0], int(f[1]), int(f[2])
            nearby = [g for g, (_, c, pos) in GENE_VARIANTS.items() if chrom == c and start < pos + 3000 and end > pos - 3000]
            if not nearby:
                continue
            key = tuple(f[:9])
            row = peaks.setdefault(key, dict(chrom=chrom, start0=start, end0=end, name=f[3], strand=f[5]))
            row[f'rep{rep}_TPM'] = int(f[-1]) / sizes[rep] * 1e6
    for row in peaks.values():
        row['active_ge1TPM_two_reps'] = sum(row.get(f'rep{i}_TPM', 0) >= 1 for i in [1,2,3]) >= 2
        row['same_strand_TSS'] = ';'.join(t['transcript_id'] for t in transcripts.values() if row['chrom'] == t['chrom'] and row['strand'] == t['strand'] and row['start0'] <= t['tss0'] < row['end0'])
        row['covers_variant'] = ';'.join(sorted({rs for rs,c,pos in GENE_VARIANTS.values() if c == row['chrom'] and row['start0'] <= pos-1 < row['end0']}))
    write(args.out/'local_CAGE.tsv', list(peaks.values()))
    (args.out/'transcript_sources.json').write_text(json.dumps([dict(path=str(p),sha256=sha(p)) for p in sources],indent=2)+'\n')
    print(json.dumps(dict(transcripts=len(all_rows), variant_features=len(features), local_CAGE_peaks=len(peaks))))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(__doc__)
    for key in ['gtf', 'rna', 'cage', 'out']:
        parser.add_argument('--' + key, type=Path, required=True)
    main(parser.parse_args())
