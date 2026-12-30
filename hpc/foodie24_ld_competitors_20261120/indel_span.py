"""Check both plausible anchored footprints for unresolved non-SNV alleles."""
import csv
import gzip
import subprocess
import tempfile
from pathlib import Path

root = Path(__file__).resolve().parents[2]
out = root / 'reports/foodie24_ld_competitors_20261120'
with gzip.open(out / 'members.tsv.gz', 'rt') as f:
    records = {(r['cell'], r['key']): r for r in csv.DictReader(f, delimiter='\t')
               if r['seq_QC'] == 'False'}
with tempfile.TemporaryDirectory() as tmp, (out / 'indel_span.tsv').open('x') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n')
    w.writerow(['cell','key','rsid','start0','end0','span_FP','span_ChIP_targets'])
    for cell in sorted({k[0] for k in records}):
        bed = Path(tmp) / 'indel.bed'
        rows = [r for (c, _), r in records.items() if c == cell]
        def interval(r):
            a = int(r['pos']) - 1
            return [r['chrom'], a, a + max(len(r['A1']), len(r['A2'])), r['key']]
        with bed.open('w') as b:
            csv.writer(b, delimiter='\t', lineterminator='\n').writerows(map(interval, rows))
        fp = root / f'data/FOODIE_latest_260818/PanCell21_NDR_FP/footprints/{cell}_NDR_Called_Footprints.bed'
        chip = next((root / f'data/TF_ChIP/ENCODE_{cell}_TF_ChIP_current_20260907_GRCh38').glob('*.peaks.bed.gz'))
        overlaps = []
        for path in [fp,chip]:
            hits = {}
            output = subprocess.check_output(['bedtools','intersect','-a',str(path),'-b',str(bed),'-wa','-wb'],text=True)
            for line in output.splitlines():
                cols = line.split('\t')
                hits.setdefault(cols[-1],set()).add(cols[3] if path == chip else '-'.join(cols[1:3]))
            overlaps.append(hits)
        for r in rows:
            key = r['key']
            w.writerow([cell,key,r['rsid'],*interval(r)[1:3],*[';'.join(sorted(x.get(key,()))) for x in overlaps]])
