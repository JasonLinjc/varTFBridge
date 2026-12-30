#!/usr/bin/env python3
"""Add complete review panels without changing evidence strata or prior exports."""
import argparse
import json
from pathlib import Path
import pandas as pd

from rescreen_foodie_candidate_chains import read, sha, HELD_KEY


def main(args):
    args.output.mkdir(parents=True, exist_ok=False)
    receipt = json.loads((args.results / 'COMPLETE.json').read_text())
    names = ['variant_cell_review.tsv', 'all_chains_preserved_with_review.tsv.gz',
             'trait_method_evidence.tsv.gz', 'review_shortlist.tsv']
    for n in names:
        assert sha(args.results / n) == receipt['outputs_sha256'][n]
    variants, chains, traits, earlier = [read(args.results / n) for n in names]
    positive = chains.loc[chains.crispr_positive_direct_ref_overlap
                          & ~chains.evidence_tier.str.startswith(('H_', 'Z_'))]
    extra = variants.loc[variants.priority.str.startswith('P1')
                         | variants.evidence_tier.str.startswith('C_')]
    keys = pd.concat([earlier[['cell', 'variant_key']], extra[['cell', 'variant_key']],
                      positive[['cell', 'variant_key']]]).drop_duplicates()
    keys = keys.loc[keys.variant_key.ne(HELD_KEY)]
    panel = variants.merge(keys, on=['cell', 'variant_key'], how='inner', validate='one_to_one')
    panel.to_csv(args.output / 'comprehensive_review_panel.tsv', sep='\t', index=False)
    traits.merge(keys, on=['cell', 'variant_key'], how='inner', validate='many_to_one').to_csv(
        args.output / 'panel_trait_method_evidence.tsv', sep='\t', index=False)
    core = chains.loc[chains.evidence_tier.str.startswith('A_')].copy()
    core['target_TSS_within_CRE'] = core.target_tss.ge(core.element_start) & core.target_tss.lt(core.element_end)
    core['variant_minus_target_TSS_bp'] = core.variant_key.str.split(':').str[1].astype(int) - 1 - core.target_tss
    core.to_csv(args.output / 'core_33_chains.tsv', sep='\t', index=False)
    positive.to_csv(args.output / 'CRISPR_region_supported_chains.tsv', sep='\t', index=False)
    variants.loc[variants.evidence_tier.str.startswith('C_')].to_csv(
        args.output / 'reference_motif_secondary_panel.tsv', sep='\t', index=False)
    info = dict(lifecycle='completed_additive_panel_export',
        purpose='Include every original P1 except held NFAT, all C, and direct-overlap CRISPR positives; no promotion',
        variant_cell_records=len(panel), unique_variants=int(panel.variant_key.nunique()),
        core_chains=len(core), core_variants=int(core.variant_key.nunique()),
        crispr_pairs=len(positive[['cell', 'variant_key', 'target_gene_id']].drop_duplicates()),
        crispr_variants=int(positive.variant_key.nunique()), evidence_tiers_modified=False,
        input_receipt_sha256=sha(args.results / 'COMPLETE.json'),
        outputs_sha256={p.name: sha(p) for p in args.output.iterdir() if p.is_file()})
    with (args.output / 'COMPLETE.json').open('x') as handle:
        json.dump(info, handle, indent=2)
    print(json.dumps(info, indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    main(p.parse_args())
