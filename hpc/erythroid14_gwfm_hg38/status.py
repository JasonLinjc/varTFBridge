#!/usr/bin/env python3
"""Read-only panel inventory; absence of a marker is not a scheduler diagnosis."""
import argparse
import csv
import json
from pathlib import Path


def status(panel):
    with (panel / 'workflow/traits.tsv').open() as handle:
        traits = [r['trait'] for r in csv.DictReader(handle, delimiter='\t')]
    result = {}
    for trait in ['MCH', *traits]:
        root = panel / 'traits' / trait
        result[trait] = dict(reused=trait == 'MCH', stages={
            s: (root / 'status' / f'{s}.complete').is_file()
            for s in ['prepared', 'imputed', 'harmonized_qc', 'hg38', 'export']})
        if trait == 'MCH':
            result[trait]['stages']['export'] = (root / 'qc/hg38_forward_export.json').is_file()
        report = root / 'qc/postfit.json'
        if report.exists():
            data = json.loads(report.read_text())
            result[trait]['counts'] = data['counts']
            result[trait]['skeptical_snps'] = data['skeptical_snps']
            result[trait]['parameters_requiring_review'] = data['parameters_requiring_review']
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--panel', type=Path, required=True)
    print(json.dumps(status(parser.parse_args().panel), indent=2))
