#!/usr/bin/env python3
"""Compare actual FINEMAP runs and preserve conditional credible-set semantics."""
import argparse
import itertools
import json
from pathlib import Path
from audit_manuscript_evidence import rows, sha, dump, write_table


def main(root):
    originals = json.loads((root / 'tables/original_three_locus_audit.json').read_text())
    result, flat = [], []
    for original in originals:
        rs = original['rsid']
        runs = []
        vectors = []
        old_vec = {r['rsid']: float(r['prob']) for r in rows(Path(original['source_path']) / 'finemap/output.snp', True)}
        for path in sorted((root / 'runs_v2' / rs).glob('*/COMPLETE.json')):
            run = json.loads(path.read_text())
            vec = {r['rsid']: float(r['prob']) for r in rows(path.parent / 'output.snp', True)}
            assert set(vec) == set(old_vec)
            vectors.append(vec)
            run['max_any_snp_pip_difference_from_original'] = max(abs(vec[k] - old_vec[k]) for k in vec)
            run['posterior_at_cap'] = run['posterior_k'][str(run['cap'])]
            run['run_path'] = str(path.parent)
            run['target_pip_difference_from_original'] = run['pip'] - original['finemap_target_pip']
            runs.append(run)
            flat.append({k: v for k, v in run.items() if k not in ['posterior_k', 'target_sets']})
        conditional = []
        for conditional_k in sorted({s['conditional_k'] for run in runs for s in run['target_sets']}):
            sets = [set(s['members']) for run in runs for s in run['target_sets'] if s['conditional_k'] == conditional_k]
            pairs = [len(a & b) / len(a | b) for a, b in itertools.combinations(sets, 2)]
            conditional.append(dict(conditional_k=conditional_k, observed_sets=len(sets),
                min_target_set_size=min(map(len, sets)), max_target_set_size=max(map(len, sets)),
                minimum_pairwise_jaccard=min(pairs) if pairs else None,
                union_members=sorted(set.union(*sets))))
        pip_values = [run['pip'] for run in runs]
        by_cap = {str(cap): [x['pip'] for x in runs if x['cap'] == cap] for cap in [10, 20]}
        preservation = root / 'runs_v2' / rs / 'PRESERVATION.json'
        result.append(dict(rsid=rs, trait=original['trait'], finished_runs=len(runs), expected_runs=6,
            run_set_complete=len(runs) == 6 and preservation.exists(),
            target_pip_min=min(pip_values) if pip_values else None,
            target_pip_max=max(pip_values) if pip_values else None, pip_by_cap=by_cap,
            all_report_convergence=all(x['convergence_reported'] for x in runs) if runs else None,
            max_posterior_at_cap=max(x['posterior_at_cap'] for x in runs) if runs else None,
            max_any_snp_pip_range=max(max(v[k] for v in vectors) - min(v[k] for v in vectors) for k in old_vec) if vectors else None,
            model_conditional_target_sets=conditional, runs=runs,
            version_caveat='Original and rerun logs report v1.4.1; current executable help reports v1.4.2. Banner inconsistency is not evidence of a binary change; original executable checksum is not established. Search stopping settings were tightened relative to original fits.',
            rng_caveat='Fresh native RNG processes; no controlled-seed CLI; hash differences do not prove statistically independent seeds.',
            ld_caveat='Same supplied LD matrix; this is search/cap sensitivity, not independent LD reference or full LD-GWAS consistency validation.',
            original_files_preserved=preservation.exists()))
    dump(root / 'tables/stability_comparison.json', result)
    if flat:
        write_table(root / 'tables/stability_runs.tsv', flat)
    validation = json.loads((root / 'tables/master_validation.json').read_text())
    assert all(sha(Path(p)) == value for p, value in validation['sources_sha256'].items())
    # Re-read the normalized table and verify source values rather than only row counts.
    output = list(rows(root / 'tables/candidate_trait_evidence.tsv.gz'))
    sources = {}
    for path in {r['genetic_source'] for r in output}:
        sources[path] = {tuple(r[k] for k in ['cell', 'variant_key', 'trait', 'locus_id']): r for r in rows(Path(path))}
    fields = ['finemap_pip', 'gctb_PIP', 'finemap_qc_screen', 'gctb_qc_screen', 'gwas_beta_alt',
              'gctb_GelmanRubin_R', 'kmax10_saturation_screen', 'ref', 'alt', 'oversized']
    seen = set()
    for row in output:
        key = tuple(row[k] for k in ['cell', 'variant_key', 'trait', 'locus_id'])
        assert key not in seen
        seen.add(key)
        source = sources[row['genetic_source']][key]
        assert all(row[k] == source[k] for k in fields)
        assert row['effect_allele'] == source['alt']
    # Add scoped overlays without replacing any frozen probability or QC field.
    cases = {'rs187500777': 'A_direct_function', 'rs57565032': 'B_genotype_association',
             'rs73900579': 'C_computational_context', 'rs4332427': 'D_unvalidated_hypothesis',
             'rs10133795': 'D_unvalidated_hypothesis', 'rs144204502': 'D_unvalidated_hypothesis'}
    for row in output:
        row['literature_review_class'] = cases.get(row['rsid'], 'not_reviewed_in_this_six_case_ledger')
        match = next((r for r in result if r['rsid'] == row['rsid'] and r['trait'] == row['trait']), None)
        row['new_stability_status'] = 'not_tested_in_this_audit'
        row['new_stability_target_pip_min'] = ''
        row['new_stability_target_pip_max'] = ''
        if match:
            row['new_stability_status'] = 'all_scheduled_searches_complete_not_full_LD_validation' if match['run_set_complete'] else 'searches_in_progress'
            row['new_stability_target_pip_min'] = match['target_pip_min'] if match['target_pip_min'] is not None else ''
            row['new_stability_target_pip_max'] = match['target_pip_max'] if match['target_pip_max'] is not None else ''
            row['new_search_cap_boundary_warning'] = any(x['posterior_at_cap'] >= 0.05 for x in match['runs'])
            row['new_search_cap_warning_rule'] = 'descriptive_overlay_any_P_at_cap_ge0.05_not_original_QC'
    write_table(root / 'tables/candidate_trait_evidence_with_audit.tsv.gz', output)
    write_table(root / 'tables/six_case_all_trait_evidence_with_audit.tsv',
                [r for r in output if r['rsid'] in cases and r['cell'] == 'K562'])
    dump(root / 'tables/independent_table_validation.json', dict(
        unique_genetic_keys=len(seen), fields_verified=fields, all_original_values_unchanged=True,
        all_input_sha256_unchanged=True, runs_complete=sum(r['finished_runs'] for r in result),
        all_runs_complete=all(r['run_set_complete'] for r in result)))
    print(json.dumps([dict(rsid=r['rsid'], completed=r['finished_runs'], pip_min=r['target_pip_min'],
                           pip_max=r['target_pip_max']) for r in result]))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, required=True)
    main(parser.parse_args().root)
