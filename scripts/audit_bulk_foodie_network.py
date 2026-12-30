#!/usr/bin/env python3
"""Independent output invariants; does not import the production builder."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def main(root):
    def read(name):
        return pd.read_csv(root / name, sep='\t', keep_default_na=False)

    c = read('chains/all_candidate_chains.tsv.gz')
    g = read('evidence/selected_trait_variant_cell.tsv.gz')
    eligible = read('evidence/all_projection_eligibility.tsv.gz')
    assert len(c) and c.chain_id.is_unique
    assert not c.duplicated(['cell', 'variant_key', 'footprint_id', 'element_id',
                            'human_program_id', 'target_gene_id', 'target_tss']).any()
    selected_keys = set(zip(g.trait, g.cell, g.variant_key))
    f = pd.to_numeric(eligible.finemap_eligible_pip, errors='coerce')
    b = pd.to_numeric(eligible.gctb_eligible_pip, errors='coerce')
    selected = eligible.loc[f.ge(.1) | b.ge(.1)]
    assert selected_keys == set(zip(selected.trait, selected.cell, selected.variant_key))
    metadata = json.loads((root / 'summary/summary.json').read_text())
    if metadata.get('region_scope', 'ordinary') == 'ordinary':
        assert not g.oversized.any()
    assert set(zip(c.cell, c.variant_key)) <= set(zip(g.cell, g.variant_key))
    positions = c.variant_key.str.split(':').str[1].astype(int) - 1
    assert (positions >= c.fp_start).all() and (positions + c.ref.str.len() <= c.fp_end).all()
    assert (positions >= c.element_start).all() and (positions + c.ref.str.len() <= c.element_end).all()
    scored = c.allele_score_status.eq('scored_center_in_fp_and_cre')
    centers = positions[scored] + pd.to_numeric(c.loc[scored, 'center_offset'])
    assert (centers >= c.loc[scored, 'fp_start']).all() and (centers < c.loc[scored, 'fp_end']).all()
    assert (centers >= c.loc[scored, 'element_start']).all() and (centers < c.loc[scored, 'element_end']).all()
    expr = c[['tf_tpm_rep1', 'tf_tpm_rep2', 'target_tpm_rep1', 'target_tpm_rep2']].apply(pd.to_numeric, errors='coerce').ge(1).all(axis=1)
    motif = pd.to_numeric(c.modulation, errors='coerce').abs().ge(.1) & pd.to_numeric(c.binding_fraction, errors='coerce').ge(.5)
    assert (expr == c.expressed_both_reps).all() and (motif == c.motif_screen_pass).all()
    strong = {}
    for key, group in g.groupby(['cell', 'variant_key']):
        a = pd.to_numeric(group.finemap_eligible_pip, errors='coerce')
        b = pd.to_numeric(group.gctb_eligible_pip, errors='coerce')
        strong[key] = bool((a.ge(.9) | b.ge(.9) | (a.ge(.5) & b.ge(.5))).any())
    expected_strong = pd.Series([strong[x] for x in zip(c.cell, c.variant_key)], index=c.index)
    assert (expected_strong == c.strong_genetic_support).all()
    assert (c.priority.str.startswith('P1') == (expr & motif & expected_strong)).all()
    assert (c.priority.str.startswith('P2') == (expr & motif & ~expected_strong)).all()
    assert (c.priority.str.startswith('P3') == ~(expr & motif)).all()
    assert c.loc[~c.cell.eq('K562'), 'ai_status'].eq('not_scored_in_this_cell').all()
    join = ['footprint_id', 'human_program_id', 'target_gene_id', 'target_tss', 'element_start', 'element_end']
    for cell, group in c.groupby('cell'):
        reference = read(f'scaffold/{cell}.reference_network.tsv.gz')
        reference = reference.loc[reference.identity_status.eq('resolved')]
        actual = set(map(tuple, reference[join].to_numpy()))
        supported = group.loc[group.reference_supported]
        assert set(map(tuple, supported[join].to_numpy())) <= actual
        extension = group.loc[~group.reference_supported]
        assert extension.motif_screen_pass.all()
        assert extension.origin.eq('allele_extension').all()
    rs = c.loc[c.variant_key.eq('10:24569461:A>G') & c.cell.eq('K562')
               & c.human_tf_symbols.isin(['GATA1', 'GATA2'])]
    assert len(rs) and rs.origin.eq('allele_extension').all()
    assert {'ARHGAP21', 'GPR158', 'PRTFDC1'} <= set(rs.loc[rs.priority.str.startswith('P1'), 'target_gene_symbol'])
    report = dict(status='passed', chains=len(c), variants=c.variant_key.nunique(),
                  selected_variants=g.variant_key.nunique(), sentinel_rs4332427_gata_chains=len(rs),
                  region_scope=metadata.get('region_scope', 'ordinary'),
                  checks=['selection', 'region_scope', 'deduplication', 'geometry', 'replicate_expression',
                          'motif_threshold', 'genetic_tiers', 'AI_cell_scope', 'reference_edge_identity', 'sentinel'])
    (root / 'summary/independent_audit.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path)
    main(p.parse_args().root)
