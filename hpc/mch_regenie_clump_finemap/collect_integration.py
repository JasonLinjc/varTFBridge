#!/usr/bin/env python3
"""Collect compact status without downloading or duplicating large result tables."""
import argparse
import csv
import json
from pathlib import Path

TRAITS = 'HC HLDRC HLSRP HP IRF MCH MCHC MCV MRV MSCV RBC RBCDW RC RP'.split()


def main(root):
    rows, missing = [], []
    for trait in TRAITS:
        path = root / 'traits' / trait
        if not (path / 'success').exists():
            missing.append(trait)
            continue
        row = json.loads((path / 'summary.json').read_text())
        row['gctb_match_status'] = json.dumps(row['gctb_match_status'], sort_keys=True)
        rows.append(row)
    if rows:
        with (root / 'trait_summary.tsv').open('w') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    result = dict(completed_traits=len(rows), missing_traits=missing,
                  loci=sum(r['loci'] for r in rows), variant_trait_rows=sum(r['rows'] for r in rows),
                  finemap_pip_ge09=sum(r['finemap_pip_ge09'] for r in rows),
                  both_pip_ge09=sum(r['both_pip_ge09'] for r in rows),
                  foodie_pip01_rows=sum(r['foodie_pip01_rows'] for r in rows),
                  foodie_ai_variant_trait_count=sum(r['foodie_ai_variants'] for r in rows),
                  interpretation='Counts are variant-trait, not unique variants; QC flags retained, no causal certification.')
    result['complete'] = not missing and result['loci'] == 4848 and result['finemap_pip_ge09'] == 5844
    (root / 'summary.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
    if not result['complete']:
        raise SystemExit('Incomplete integration or counts differ from validated FINEMAP inventory')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    main(p.parse_args().root)
