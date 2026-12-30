#!/usr/bin/env python3
"""Collect FINEMAP-only integrity status for all 15 full oversized regions."""
import argparse
import csv
import json
from pathlib import Path

from finemap_only import validate


def main(code):
    tasks = json.loads((code / 'all_tasks.json').read_text())
    records = []
    for task in tasks:
        loc = Path(task['root']) / 'loci' / task['locus_id']
        rec = dict(trait=task['trait'], locus_id=task['locus_id'],
                   finemap='missing', variants='', pip_ge_09='')
        if (loc / 'finemap/success').exists():
            try:
                rec['variants'], rec['pip_ge_09'] = validate(loc)
                rec['finemap'] = 'validated_execution'
            except Exception as exc:
                rec['finemap'] = 'invalid: ' + str(exc)
        records.append(rec)
    with (code / 'finemap_status.tsv').open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)
    complete = sum(r['finemap'] == 'validated_execution' for r in records)
    (code / 'summary.json').write_text(json.dumps(dict(
        oversized_regions=len(records), finemap_complete=complete,
        scientific_qc='Pending search robustness, LD mismatch and kmax=10 sensitivity review',
        susie='Not requested; existing outputs preserved'), indent=2) + '\n')
    if complete != 15 or len(records) != 15:
        raise SystemExit('Incomplete or invalid oversized FINEMAP results')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--code', type=Path, required=True)
    main(parser.parse_args().code)
