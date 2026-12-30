#!/usr/bin/env python3
"""Export the bounded original P1 chain set without claiming calibrated support."""
import json
import pandas as pd

from expand_foodie_site_background import ROOT, read


def main():
    source = ROOT / 'results'
    chain = read(source / 'chains_preserved_with_v2.tsv.gz')
    long = read(source / 'chain_evidence_v2_by_trait_method.tsv.gz')
    p1 = chain.loc[chain.priority.str.startswith('P1')].copy()
    records = long.loc[long.chain_id.isin(p1.chain_id) & long.is_program_target].copy()
    records['v2_n_controls'] = pd.to_numeric(records.v2_n_controls, errors='coerce')
    coverage = records.groupby('chain_id').agg(min_matched_controls=('v2_n_controls', 'min'),
        max_matched_controls=('v2_n_controls', 'max')).reset_index()
    p1 = p1.merge(coverage, on='chain_id', how='left', validate='one_to_one')
    columns = ['chain_id', 'cell', 'rsid', 'variant_key', 'human_tf_symbols', 'human_program_id',
        'selected_motif_id', 'selected_motif_reference_supported', 'reference_supported',
        'footprint_id', 'chrom', 'fp_start', 'fp_end', 'element_id', 'element_start', 'element_end',
        'target_gene_id', 'target_gene_symbol', 'target_tss', 're2g_score', 're2g_accession',
        'tf_tpm_rep1', 'tf_tpm_rep2', 'target_tpm_rep1', 'target_tpm_rep2',
        'traits', 'genetic_evidence', 'strongest_qc_pip', 'modulation', 'binding_fraction',
        'ai_status', 'ai_direction', 'priority', 'origin', 'base_edge_member',
        'candidate_genes_at_variant_cell', 'candidate_tf_programs_at_variant_cell',
        'v2_best_exploratory_tier', 'min_matched_controls', 'max_matched_controls',
        'v2_supported_records', 'v2_provisional_A_records']
    path = source / 'summary/P1_unresolved_chain_review.tsv'
    assert not path.exists()
    p1[columns].to_csv(path, sep='\t', index=False)
    print(json.dumps(dict(exported_original_P1_chains=len(p1), unique_variants=p1.variant_key.nunique(),
        maximum_matched_controls=int(p1.max_matched_controls.max()), output=str(path))))


if __name__ == '__main__':
    main()
