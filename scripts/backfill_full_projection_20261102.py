"""Extend the additive MCH evidence overlay to the full 14-trait projection."""
import hashlib
import json
from pathlib import Path

import pandas as pd

BASE = Path('/__vartfbridge__/work/varTFBridge')
OUT = BASE / 'candidate_finemap_panel_20261102'
SOURCE = BASE / 'foodie_erythroid14_projection_20261022/results/evidence/all_projection_eligibility.tsv.gz'


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    return pd.read_csv(p, sep='\t', dtype=str, keep_default_na=False)


def main():
    destination = OUT / SOURCE.name
    assert not destination.exists()
    before = digest(SOURCE)
    original = read(SOURCE)
    result = original.copy()
    pair = json.loads((OUT / 'pair_FOODIE_motif_AI_comparison.json').read_text())
    cols = list(pair[0]['new_genetics'])
    for col in cols:
        result[col] = ''
    matches = {}
    for entry in pair:
        mask = result.variant_key.eq(entry['variant_key']) & result.trait.eq('MCH')
        matches[entry['rsid']] = int(mask.sum())
        for col, value in entry['new_genetics'].items():
            result.loc[mask, col] = value
    result.to_csv(destination, sep='\t', index=False)
    recovered = read(destination)
    assert recovered[list(original.columns)].equals(original)
    assert not recovered.loc[~recovered.trait.eq('MCH'), cols].ne('').any().any()
    assert digest(SOURCE) == before
    receipt = dict(rows=len(original), source=str(SOURCE), source_sha256=before,
                   output_sha256=digest(destination), matched_rows=matches,
                   original_columns_roundtrip_equal=True, other_traits_unchanged=True)
    (OUT / 'full_projection_validation.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt))


if __name__ == '__main__':
    main()
