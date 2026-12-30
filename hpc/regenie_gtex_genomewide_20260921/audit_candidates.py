#!/usr/bin/env python3
"""Resolve old unordered candidate IDs using existing reference-validated records."""
import argparse
import tempfile
from pathlib import Path

import pandas as pd
import polars as pl

from common import normalize_variants, save_json, sha256


def main(root):
    path = root/'metadata/candidates.tsv'
    candidates = pd.read_csv(root/'metadata/foodie702.tsv', sep='\t', dtype={'chrom': str})
    candidates = candidates[['variant_key','chrom','pos','ref','alt','gwfm_ids','foodie_id','max_pip']].copy()
    candidates['chrom'] = candidates.chrom.str.removeprefix('chr')
    sources = [root.parent/name/'variant_metadata.parquet' for name in [
        'erythroid14_gwfm_missing_local_alphagenome_20260920',
        'erythroid14_gwfm_missing_rs84_local_alphagenome_20260920',
        'erythroid14_gwfm_missing_opentargets7_local_alphagenome_20260920',
        'erythroid14_gwfm_held45_dual_local_alphagenome_20260920']]
    records = []
    for source in sources:
        for row in pl.read_parquet(source).to_dicts():
            row['mapping_provenance'] = source.parent.name + ':' + str(row.get('ref_alt_source', 'resolved_record'))
            records.append(row)
    lookup = {}
    for row in records:
        k = (str(row['chrom']), row['pos'], tuple(sorted([row['ref'], row['alt']])))
        lookup.setdefault(k, set()).add((row['ref'], row['alt'], row['mapping_provenance']))
    candidates['allele_mapping_source'] = 'original_reference_validated_alleles'
    missing = candidates.ref.isna() | candidates.alt.isna()
    for idx, row in candidates.loc[missing].iterrows():
        alleles = row.variant_key.rsplit(':', 1)[-1].split('/')
        matches = lookup.get((row.chrom, row.pos, tuple(sorted(alleles))), set())
        orientations = {(r, a) for r, a, _ in matches}
        if len(orientations) == 1:
            ref, alt = next(iter(orientations))
            candidates.loc[idx, ['ref', 'alt']] = [ref, alt]
            candidates.loc[idx, 'allele_mapping_source'] = 'existing_AlphaGenome_metadata:' + ';'.join(sorted({s for _, _, s in matches}))
        else:
            candidates.loc[idx, 'allele_mapping_source'] = 'unresolved_or_conflicting_existing_records'
    with tempfile.TemporaryDirectory(dir=root/'scratch', prefix='candidate_audit_') as tmp:
        normalized, rejected = normalize_variants(candidates, Path(tmp))
    candidates['match_key'] = candidates.variant_key.map(normalized.set_index('variant_key').key).fillna('')
    candidates['match_pos'] = candidates.variant_key.map(normalized.set_index('variant_key').normalized_pos).astype('Int64')
    candidates['allele_match_status'] = candidates.match_key.map(lambda k: 'reference_normalized' if k else 'unresolved_alleles')
    rejected.to_csv(root/'qc/candidate_allele_unresolved.tsv', sep='\t', index=False)
    candidates.to_csv(path, sep='\t', index=False)
    save_json(root/'metadata/candidate_audit.json', dict(total=len(candidates),
        original_missing_alleles=int(missing.sum()), normalized=len(normalized), unresolved=len(rejected),
        allele_sources={str(source):sha256(source) for source in sources},
        normalized_key_differences=int((normalized.variant_key != normalized.key).sum())))
    print((root/'metadata/candidate_audit.json').read_text(), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    main(p.parse_args().root)
