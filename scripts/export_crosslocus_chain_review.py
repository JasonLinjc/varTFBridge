#!/usr/bin/env python3
"""Export every original P1 chain with local versus cross-locus coverage."""
import json
import pandas as pd

from crosslocus_background_common import ROOT, read, save_json


def main():
    out = ROOT / 'results'
    assert (out / 'COMPLETE.json').exists()
    d = read(out / 'chain_evidence_v3_by_trait_method.tsv.gz')
    chain = read(out / 'chains_preserved_with_v3.tsv.gz')
    p1 = chain.loc[chain.priority.str.startswith('P1')].copy()
    long = d.loc[d.chain_id.isin(p1.chain_id) & d.is_program_target].copy()
    for column in ['v2_n_controls', 'v3_primary_n_controls', 'v3_primary_n_units', 'v3_primary_n_chromosomes']:
        long[column] = pd.to_numeric(long[column], errors='coerce')
    agg = long.groupby('chain_id').agg(local_controls_max=('v2_n_controls', 'max'),
        cross_controls_min=('v3_primary_n_controls', 'min'), cross_controls_max=('v3_primary_n_controls', 'max'),
        cross_units_max=('v3_primary_n_units', 'max'), cross_chromosomes_max=('v3_primary_n_chromosomes', 'max'),
        inaccessible_trait_method_records=('v3_primary_status', lambda x: int(x.eq('target_not_joint_DNase').sum()))).reset_index()
    p1 = p1.merge(agg, on='chain_id', how='left', validate='one_to_one')
    columns = ['chain_id', 'cell', 'rsid', 'variant_key', 'human_tf_symbols', 'selected_motif_id',
        'selected_motif_reference_supported', 'reference_supported', 'footprint_id', 'chrom', 'fp_start', 'fp_end',
        'element_id', 'element_start', 'element_end', 'target_gene_id', 'target_gene_symbol', 'target_tss',
        're2g_score', 're2g_accession', 'traits', 'genetic_evidence', 'strongest_qc_pip',
        'modulation', 'binding_fraction', 'ai_status', 'ai_direction', 'priority', 'base_edge_member',
        'candidate_genes_at_variant_cell', 'candidate_tf_programs_at_variant_cell',
        'v3_best_exploratory_tier', 'local_controls_max', 'cross_controls_min', 'cross_controls_max',
        'cross_units_max', 'cross_chromosomes_max', 'inaccessible_trait_method_records',
        'v3_primary_candidate_records', 'v3_robust_candidate_records', 'v3_A_records']
    path = out / 'summary/P1_chain_local_cross_comparison.tsv'
    assert not path.exists()
    p1[columns].to_csv(path, sep='\t', index=False)
    exact = long.drop_duplicates(['trait', 'method', 'cell', 'variant_key', 'selected_motif_id'])
    counts = dict(original_P1_chains=len(p1), unique_P1_variants=p1.variant_key.nunique(),
        exact_P1_site_records=len(exact), P1_status=exact.v3_primary_status.value_counts().to_dict(),
        P1_records_cross_gt_local=int(exact.v3_primary_n_controls.gt(exact.v2_n_controls).sum()),
        P1_max_cross_controls=int(exact.v3_primary_n_controls.max()),
        local_and_cross_have_different_matching_universes=True)
    save_json(out / 'summary/P1_comparison_summary.json', counts)
    print(json.dumps(counts, indent=2))


if __name__ == '__main__':
    main()
