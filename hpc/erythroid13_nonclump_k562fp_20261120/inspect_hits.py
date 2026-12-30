"""Read candidate LD rows for reciprocal and alternate-index checks, plus archived sets."""
import csv
from itertools import islice
from pathlib import Path

out = Path(__file__).resolve().parent / 'collection'
with (out / 'case_checks.tsv').open('x') as report:
    writer = csv.writer(report, delimiter='\t', lineterminator='\n')
    writer.writerow(['rsid', 'regional_indexes', 'indexes_in_fit', 'max_r2_index',
                     'max_r2_any_index', 'reciprocal_region_lead_r2',
                     'susie_set_sizes', 'finemap_MAP_set_sizes'])
    for h in csv.DictReader((out/'eligible.tsv').open(), delimiter='\t'):
        d = Path(h['source'])
        lo, hi = map(int, h['locus'].split('_')[-2:])
        ids = (d/'ld.snplist').read_text().split()
        idx = {v:i for i,v in enumerate(ids)}
        with (d/'ld.ld').open('rb') as fh:
            ld = list(map(float, next(islice(fh, idx[h['rsid']], None)).split()))
        assert len(ld) == len(ids) and abs(ld[idx[h['rsid']]]-1) < 1e-9
        r2 = ld[idx[h['lead']]] ** 2
        assert abs(r2 - float(h['r2_lead'])) < 1e-7
        with (d.parent.parent/'clumps'/(h['chrom']+'.clumped')).open() as fh:
            lines = (line.split() for line in fh if line.strip())
            header = next(lines)
            selected = [row[header.index('SNP')] for row in lines if lo <= int(row[header.index('BP')]) <= hi]
        index_r2 = {v:ld[idx[v]]**2 for v in selected if v in idx}
        strongest = max(index_r2, key=index_r2.get)
        with (d/'susie/credible_sets.tsv').open() as fh:
            sets = {}
            for row in csv.DictReader(fh, delimiter='\t'):
                sets.setdefault(row['credible_set'], []).append(row['rsid'])
        with (d/'finemap'/('output.cred'+h['FM_MAP_k'])).open() as fh:
            lines = (line.split() for line in fh if line.strip() and not line.startswith('#'))
            header = next(lines)
            fm_sets = {k:[] for k in header if k.startswith('cred')}
            for row in lines:
                for k in fm_sets:
                    v = row[header.index(k)]
                    if v not in ('NA','0','-'):
                        fm_sets[k].append(v)
        def sizes(sets):
            return ','.join(f'{k}={len(v)}' for k,v in sets.items() if h['rsid'] in v)
        writer.writerow([h['rsid'], len(selected), len(index_r2), strongest,
                         index_r2[strongest], r2, sizes(sets), sizes(fm_sets)])
