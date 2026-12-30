#!/usr/bin/env python3
"""Bounded descriptive tables; no new score, threshold or chain selection."""
import json
import pandas as pd

from expand_foodie_site_background import ROOT, read


def main():
    out = ROOT / 'results'
    assert (out / 'COMPLETE.json').exists()
    site = read(out / 'site_background_v2.tsv.gz')
    chain = read(out / 'chain_evidence_v2_by_trait_method.tsv.gz')
    summary = out / 'summary'
    p1 = chain.loc[chain.priority.str.startswith('P1') & chain.is_program_target]
    rows = []
    for (cell, key), frame in p1.groupby(['cell', 'variant_key']):
        unique = frame.drop_duplicates(['trait', 'method', 'selected_motif_id'])
        count = pd.to_numeric(unique.v2_n_controls, errors='coerce')
        rows.append(dict(cell=cell, variant_key=key, rsid=frame.rsid.iloc[0],
            original_chains=frame.chain_id.nunique(), exact_site_records=len(unique),
            traits=';'.join(sorted(set(frame.trait))),
            tf_hypotheses=';'.join(sorted(set(frame.human_tf_symbols))),
            gene_hypotheses=';'.join(sorted(set(frame.target_gene_symbol))),
            ai_status=';'.join(sorted(set(frame.ai_status))),
            new_controls_min=int(count.min()), new_controls_max=int(count.max()),
            old_controls_max=int(pd.to_numeric(unique.v2_old_n_controls).max()),
            records_gaining_controls=int(pd.to_numeric(unique.v2_n_added_controls).gt(0).sum()),
            records_n_ge20=int(count.ge(20).sum()), records_n_ge100=int(count.ge(100).sum()),
            background_supported_screen_records=int(frame.v2_candidate_screen_pass.sum()),
            interpretation='strong_existing_evidence_background_unresolved'))
    pd.DataFrame(rows).to_csv(summary / 'P1_variant_cell_summary.tsv', sep='\t', index=False)
    stages = ['n_same_locus', 'n_same_maf', 'n_same_substitution', 'n_valid_sequence',
              'n_same_gc', 'binding_only_n', 'n_controls']
    diagnostics = []
    for trait, frame in site.groupby('trait'):
        unresolved = pd.Series(True, index=frame.index)
        for stage in stages:
            first_zero = unresolved & frame[stage].eq(0)
            diagnostics.append(dict(trait=trait, stage=stage, first_zero_records=int(first_zero.sum()),
                                    total_site_records=len(frame)))
            unresolved &= ~first_zero
        diagnostics.append(dict(trait=trait, stage='retained_nonzero', first_zero_records=int(unresolved.sum()),
                                total_site_records=len(frame)))
    pd.DataFrame(diagnostics).to_csv(summary / 'first_zero_attrition.tsv', sep='\t', index=False)
    counts = dict(site_records=len(site), records_gaining_controls=int(site.n_added_controls.gt(0).sum()),
        old_total_final_control_memberships=int(site.old_n_controls.sum()),
        new_total_final_control_memberships=int(site.n_controls.sum()),
        max_final_controls=int(site.n_controls.max()), zero_final_controls=int(site.n_controls.eq(0).sum()),
        P1_unique_variants=p1.variant_key.nunique(), P1_variant_cells=len(rows),
        P1_exact_site_records=len(p1.drop_duplicates(['trait', 'method', 'cell', 'variant_key', 'selected_motif_id'])),
        counts_are_correlated_memberships_not_independent_controls=True)
    with (summary / 'attrition_summary.json').open('x') as handle:
        json.dump(counts, handle, indent=2)
        handle.write('\n')
    print(json.dumps(counts, indent=2), flush=True)


if __name__ == '__main__':
    main()
