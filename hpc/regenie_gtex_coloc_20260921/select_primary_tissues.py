#!/usr/bin/env python3
"""Restrict primary evidence to the user's Whole Blood and Spleen tissues."""
import argparse
import csv
import json
from pathlib import Path


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write(path, rows, fields=None):
    fields = fields or list(rows[0])
    with path.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def number(row, key):
    try:
        return float(row[key])
    except (KeyError, ValueError):
        return float('-inf')


def main(root):
    tissues = {'Whole_Blood', 'Spleen'}
    out = root/'results/blood_spleen'
    out.mkdir(exist_ok=True)
    comparisons = [r for r in read(root/'results/coloc_summary_all.tsv') if r['tissue'] in tissues]
    candidates = [r for r in read(root/'results/ranked_candidate_comparisons.tsv') if r['tissue'] in tissues]
    primary = [r for r in comparisons if number(r, 'half_window_bp') == 500000]
    assert len(primary) == 36 * 14 * 2
    assert len(comparisons) == 36 * 14 * 2 * 2
    assert {r['tissue'] for r in candidates} == tissues
    candidates.sort(key=lambda r: (number(r,'H4_p12_1e_6'), number(r,'candidate_conditional_H4_posterior')), reverse=True)
    write(out/'coloc_comparisons.tsv', comparisons)
    write(out/'candidate_comparisons.tsv', candidates)
    short_fields = ['variant','gene','trait','tissue','crispr_status','PP.H4','H4_p12_1e_6',
        'H4_1Mb','H4_conservative_1Mb','candidate_in_shared','candidate_conditional_H4_posterior',
        'candidate_conditional_1Mb','top_shared_rsid','n_common','eqtl_coverage',
        'robust_regional_coloc_both_windows']
    write(out/'top20_comparisons.tsv', candidates[:20], short_fields)
    ranked = read(root.parent/'crispr_coloc_chain_review_20260921/ranked_chains.tsv')
    wanted = {(r['variant'],r['gene']) for r in ranked}
    best = {}
    for row in sorted(candidates, key=lambda r: number(r,'PP.H4'), reverse=True):
        pair = row['variant'],row['gene']
        if pair in wanted:
            best.setdefault(pair,row)
    chosen = sorted(best.values(), key=lambda r: number(r,'H4_p12_1e_6'), reverse=True)
    assert len(chosen) == len(wanted) == 10
    write(out/'shortlist_best_primary_context.tsv',chosen,short_fields)
    robust = [r for r in candidates if number(r,'H4_p12_1e_6') >= .8 and number(r,'H4_conservative_1Mb') >= .8]
    summary = dict(primary_tissues=sorted(tissues),other_tissues='Secondary context only; excluded from primary ranking',
        traits=14,genes=36,loci=8,candidate_variants=9,
        comparisons_both_windows=len(comparisons),primary_comparisons=len(primary),
        tested_both_windows=sum(r['status']=='tested' for r in comparisons),
        primary_H4_ge_0_8=sum(number(r,'PP.H4')>=.8 for r in primary),
        primary_conservative_H4_ge_0_8=sum(number(r,'H4_p12_1e_6')>=.8 for r in primary),
        robust_candidate_rows_both_windows=len(robust),
        robust_crispr_positive_candidate_rows=sum(r['crispr_status']=='positive' for r in robust),
        computation='Subset of completed REGENIE coloc; no new statistical fit or changed priors')
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
    for row in chosen:
        print('\t'.join(row[x] for x in ['variant','gene','trait','PP.H4','H4_p12_1e_6','candidate_conditional_H4_posterior','top_shared_rsid']))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    main(parser.parse_args().root)
