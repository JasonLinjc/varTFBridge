#!/usr/bin/env python3
"""Compact, non-overlapping variant-level counts from completed bulk outputs."""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd


def main(root):
    variants = pd.read_csv(root / 'chains/variant_cell_summary.tsv.gz', sep='\t', keep_default_na=False)
    chains = pd.read_csv(root / 'chains/all_candidate_chains.tsv.gz', sep='\t', keep_default_na=False, low_memory=False)
    assert not variants.duplicated(['cell', 'variant_key']).any()
    p1 = chains.loc[chains.priority.str.startswith('P1')]
    selected = variants.loc[variants.priority.str.startswith('P1')].copy()
    # Report P1 chain count separately from each variant's full set of possible chains.
    counts = p1.groupby(['cell', 'variant_key']).size().rename('P1_chain_count')
    selected = selected.merge(counts, on=['cell', 'variant_key'], validate='one_to_one')
    selected.to_csv(root / 'summary/P1_variant_cell_shortlist.tsv', sep='\t', index=False)
    best = variants.groupby(['cell', 'priority']).size().rename('variants').reset_index()
    best.to_csv(root / 'summary/best_tier_variant_counts.tsv', sep='\t', index=False)
    origins = p1.groupby(['cell', 'origin']).agg(chains=('chain_id', 'size'), variants=('variant_key', 'nunique')).reset_index()
    origins.to_csv(root / 'summary/P1_origin_counts.tsv', sep='\t', index=False)
    compact = dict(P1_unique_variants=p1.variant_key.nunique(), P1_variant_cell_pairs=len(selected),
                   P1_chains=len(p1), P1_allele_extension_chains=int(p1.origin.eq('allele_extension').sum()),
                   P1_reference_supported_chains=int(p1.reference_supported.sum()),
                   P1_selected_motif_reference_supported_chains=int(p1.selected_motif_reference_supported.sum()),
                   K562_P1_AI=selected.loc[selected.cell.eq('K562')].ai_status.value_counts().to_dict(),
                   note='Best-tier counts are mutually exclusive within cell; chain-level tier counts are not. P1 is heuristic.')
    (root / 'summary/variant_level_summary.json').write_text(json.dumps(compact, indent=2) + '\n')
    manifest = {}
    for folder in ('scaffold', 'evidence', 'chains', 'summary'):
        for path in sorted((root / folder).iterdir()):
            if path.is_file():
                manifest[str(path.relative_to(root))] = dict(size_bytes=path.stat().st_size,
                                                           sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    (root / 'output_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(json.dumps(compact, indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path)
    main(p.parse_args().root)
