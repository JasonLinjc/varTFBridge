#!/usr/bin/env python3
"""Read public small peak files in memory; retain only locus evidence, not bulk data."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
from urllib.request import Request, urlopen


def inspect(record):
    url = 'https://www.encodeproject.org' + record['href']
    try:
        with urlopen(Request(url, headers={'User-Agent': 'varTFBridge-evidence-audit'}), timeout=30) as r:
            blob = r.read(2000001)
        assert len(blob) <= 2000000
        assert hashlib.md5(blob).hexdigest() == record['md5sum']
        pos, fp_start, fp_end = 34908599, 34908572, 34908605
        near = []
        total = 0
        for line in gzip.decompress(blob).decode().splitlines():
            if not line or line.startswith(('#', 'track', 'browser')):
                continue
            total += 1
            row = line.split('\t')
            if row[0] != 'chr21':
                continue
            start, end = int(row[1]), int(row[2])
            distance = max(start - pos, pos - (end - 1), 0)
            summit = start + int(row[9]) if len(row) >= 10 and int(row[9]) >= 0 else None
            near.append(dict(start0=start, end0=end, distance_bp=distance,
                             snp_overlap=start <= pos < end,
                             footprint_overlap_bp=max(0, min(end, fp_end) - max(start, fp_start)),
                             summit0=summit, snp_minus_summit_bp=pos - summit if summit is not None else None,
                             signal_value=float(row[6]), raw_peak_fields=row))
        return dict(accession=record['accession'], experiment=record['dataset'],
                    output_type=record['output_type'], replicates=record['biological_replicates'],
                    assembly=record['assembly'], source=url, md5=record['md5sum'],
                    md5_verified=True, total_peaks=total,
                    overlap=[a for a in near if a['snp_overlap']],
                    nearest=sorted(near, key=lambda a: a['distance_bp'])[:2])
    except Exception as error:
        return dict(accession=record['accession'], error_type=type(error).__name__,
                    inspected=False)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--metadata', type=Path, required=True)
    args = parser.parse_args()
    data = json.loads(args.metadata.read_text())
    rows = data['records']
    assert len(rows) == 12
    assert all(r['assembly'] == 'GRCh38' and r['status'] == 'released' for r in rows)
    with ThreadPoolExecutor(max_workers=4) as pool:
        result = list(pool.map(inspect, rows))
    print(json.dumps(dict(variant='21:34908600:T>C', coordinate_system='BED 0-based half-open',
                          footprint=[34908572, 34908605], results=result), indent=2))


if __name__ == '__main__':
    main()
