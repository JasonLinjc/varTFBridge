"""Add versioned MCH FINEMAP evidence; preserve every source column and QC flag."""
import hashlib
import json
from pathlib import Path

import pandas as pd

BASE = Path('/__vartfbridge__/work/varTFBridge')
OUT = BASE / 'candidate_finemap_panel_20261102'
OLD = BASE / 'foodie_ota_candidate_review_20261026/results_v2'
RUN = BASE / 'rs2072596_reference_qc_rerun_20261029/attempt2'
KEYS = {'rs2072596': '19:12885686:A>G', 'rs80326512': '19:12883804:C>T'}


def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1048576), b''):
            h.update(b)
    return h.hexdigest()


def read(p):
    return pd.read_csv(p, sep='\t', dtype=str, keep_default_na=False)


def save(name, obj):
    (OUT / name).write_text(json.dumps(obj, indent=2, ensure_ascii=False) + '\n')


def main():
    OUT.mkdir(exist_ok=False)
    sources = {}
    summary = json.loads((RUN / 'comparison/summary.json').read_text())
    assert summary['completed'] == 18
    sources[str(RUN / 'comparison/summary.json')] = sha(RUN / 'comparison/summary.json')
    rows = []
    for d in sorted((RUN / 'runs').iterdir()):
        metrics = json.loads((d / 'COMPLETE.json').read_text())
        snps = pd.read_csv(d / 'output.snp', sep=r'\s+')
        sources[str(d / 'COMPLETE.json')] = sha(d / 'COMPLETE.json')
        sources[str(d / 'output.snp')] = sha(d / 'output.snp')
        for rs, key in KEYS.items():
            hit = snps.loc[snps.rsid.eq(rs)]
            assert len(hit) == 1
            row = hit.iloc[0]
            chrom, pos, alleles = key.split(':')
            assert int(row.position) == int(pos)
            assert {row.allele1, row.allele2} == set(alleles.split('>'))
            rows.append(dict(rsid=rs, variant_key=key, trait='MCH', branch=metrics['branch'],
                             cap=metrics['cap'], replicate=metrics['replicate'], pip=float(row.prob),
                             posterior_at_cap=metrics['posterior_at_cap'],
                             numerical_pass=metrics['numerical_configurations_ok'],
                             finite_likelihood=metrics['best_configuration_finite_log_likelihood'],
                             target_conditional_CS=metrics['target_map_model_credible_sets']))
    save('pair_36_run_evidence.json', rows)
    overlay = {}
    for rs, key in KEYS.items():
        extra = {'new_finemap_trait': 'MCH', 'new_finemap_source': str(RUN),
                 'new_finemap_scope': 'genetic_evidence_only_no_TF_gene_or_priority_override'}
        for branch in ('wgs_qc', 'gel_qc'):
            for cap in (10, 20, 30):
                pips = [x['pip'] for x in rows if x['rsid'] == rs and x['branch'] == branch and x['cap'] == cap]
                extra[f'new_{branch}_k{cap}_pip_min'] = str(min(pips))
                extra[f'new_{branch}_k{cap}_pip_max'] = str(max(pips))
            extra[f'new_{branch}_regional_sensitivity_pass'] = str(next(x for x in summary['branches'] if x['branch'] == branch)['prespecified_sensitivity_pass'])
        overlay[key] = extra
    validation = []
    for filename in ('all_component_chain_review.tsv.gz', 'chain_component_14trait_QC.tsv.gz'):
        src = OLD / filename
        sources[str(src)] = sha(src)
        # Stream larger trait table; each original field is round-trip checked.
        import gzip
        target = OUT / filename
        count = matched = 0
        with gzip.open(target, 'wt') as handle:
            for frame in pd.read_csv(src, sep='\t', dtype=str, keep_default_na=False, chunksize=20000):
                oldcols = list(frame.columns)
                original = frame.copy()
                for col in next(iter(overlay.values())):
                    frame[col] = ''
                for key, extra in overlay.items():
                    mask = frame.variant_key.eq(key)
                    if 'trait' in oldcols:
                        mask &= frame.trait.eq('MCH')
                    matched += int(mask.sum())
                    for col, value in extra.items():
                        frame.loc[mask, col] = value
                assert frame[oldcols].equals(original)
                frame.to_csv(handle, sep='\t', index=False, header=count == 0)
                count += len(frame)
        n = 0
        for a, b in zip(pd.read_csv(src, sep='\t', dtype=str, keep_default_na=False, chunksize=20000),
                        pd.read_csv(target, sep='\t', dtype=str, keep_default_na=False, chunksize=20000)):
            assert a.equals(b[list(a.columns)])
            n += len(b)
        assert n == count and sha(src) == sources[str(src)]
        validation.append(dict(file=filename, rows=count, rows_with_new_evidence=matched,
                               original_columns_roundtrip_equal=True, sha256=sha(target)))
    chains = read(OLD / 'all_component_chain_review.tsv.gz')
    fp_path = BASE / 'foodie_three_cell_20261020/input/K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz'
    ai_path = BASE / 'foodie702_four_models_20260924/outputs/primary_edit_scores.tsv.gz'
    net_path = BASE / 'foodie_erythroid14_projection_20261022/results/scaffold/K562.reference_network.tsv.gz'
    fps, ai, net = read(fp_path), read(ai_path), read(net_path)
    for p in (fp_path, ai_path, net_path):
        sources[str(p)] = sha(p)
    comparisons = []
    for rs, key in KEYS.items():
        pos = int(key.split(':')[1]) - 1
        f = fps.loc[fps.Chrom.eq('chr19') & (fps.Start.astype(int) <= pos) & (fps.End.astype(int) > pos)]
        c = chains.loc[chains.variant_key.eq(key) & chains.cell.eq('K562')]
        a = ai.loc[ai.match_key.eq(key) & ai.cell.eq('K562')]
        e = net.loc[net.chrom.eq('chr19') & (net.element_start.astype(int) <= pos) & (net.element_end.astype(int) > pos)]
        e = e[['element_start', 'element_end', 'element_class', 'target_gene_symbol', 'target_tss', 're2g_score']].drop_duplicates()
        comparisons.append(dict(rsid=rs, variant_key=key, new_genetics=overlay[key],
                                raw_K562_FOODIE_overlaps=f.to_dict('records'),
                                candidate_chain_rows=len(c),
                                candidate_TFs=sorted(set(c.human_tf_symbols)),
                                candidate_genes=sorted(set(c.target_gene_symbol)),
                                motifs=c[['selected_motif_id', 'human_tf_symbols', 'origin', 'reference_supported', 'ref_score', 'alt_score', 'delta_alt_ref']].drop_duplicates().to_dict('records'),
                                AI_outputs=a.to_dict('records'),
                                AI_coverage_state='available' if len(a) else 'not_in_frozen_four_model_scores_not_negative',
                                overlapping_network_CREs=e.to_dict('records')))
    save('pair_FOODIE_motif_AI_comparison.json', comparisons)
    # Bounded candidate-level inventory, original tiers and summaries retained.
    focus = set(read(OLD / 'ordinary_pair_supported_variant_review.tsv').rsid)
    focus.update(read(OLD / 'P1_14_variant_diagnostics.tsv').rsid)
    focus.update(KEYS)
    cols = ['rsid', 'variant_key', 'primary_ordinary_priority', 'ai_status', 'ai_direction', 'ai_family_directions']
    review = chains.loc[chains.cell.eq('K562') & chains.rsid.isin(focus), cols].drop_duplicates()
    for col in next(iter(overlay.values())):
        review[col] = review.variant_key.map(lambda k: overlay.get(k, {}).get(col, ''))
    review.to_csv(OUT / 'candidate_variant_inventory.tsv', sep='\t', index=False)
    save('source_sha256.json', sources)
    save('validation.json', {'source_columns_and_QC_preserved': validation,
                            'pair_run_rows': len(rows), 'all_18_complete': True,
                            'proxy_is_separate_comparison_not_fabricated_FOODIE_chain': True,
                            'old_priority_and_GCTB_unchanged': True})
    save('finemap_summary.json', summary)
    print(json.dumps({'validation': validation, 'pair': [{'rsid': x['rsid'], 'FP': len(x['raw_K562_FOODIE_overlaps']), 'AI': len(x['AI_outputs']), 'CRE': x['overlapping_network_CREs']} for x in comparisons]}))


if __name__ == '__main__':
    main()
