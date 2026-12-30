#!/usr/bin/env python3
"""Produce compact review tables from the HPC live fine-mapping audit."""
import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

NAMED = {'rs79548834', 'rs144204502', 'rs140674337', 'rs4332427', 'rs10133795',
         'rs187500777', 'rs2720659', 'rs3213141', 'rs146365324', 'rs1123339',
         'rs191936807', 'rs6088438', 'rs571661757', 'rs57565032', 'rs34651',
         'rs73900579', 'rs649540', 'rs183820769'}


def number(row, field):
    try:
        return float(row[field])
    except (KeyError, ValueError, TypeError):
        return None


def write(path, rows):
    if not rows:
        return
    with path.open('w') as f:
        w = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for r in rows for k in r)), delimiter='\t')
        w.writeheader()
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--panel', type=Path, required=True)
    args = p.parse_args()
    with (args.root/'foodie_candidate_method_comparison.tsv').open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    groups = defaultdict(list)
    paired = []
    k10_cache = {}
    for r in rows:
        loc_key = (r['trait'], r.get('locus_id',''))
        if loc_key not in k10_cache:
            weight = ''
            if loc_key[1] and r.get('finemap_finished') == 'True':
                path = args.panel/'traits'/loc_key[0]/'loci'/loc_key[1]/'finemap/output.cred10'
                if path.exists():
                    with path.open() as handle:
                        weight = float(next(handle).strip().rsplit('=',1)[1])
            k10_cache[loc_key] = weight
        r['finemap_k10_credible_file_posterior'] = k10_cache[loc_key]
        r['finemap_k10_limit_flag'] = (k10_cache[loc_key] > .05) if k10_cache[loc_key] != '' else ''
        groups[r['variant_key']].append(r)
        s, f = number(r,'susie_pip'), number(r,'finemap_pip')
        r['paired_min_pip_for_sort_only'] = min(s,f) if s is not None and f is not None else ''
        if s is not None and f is not None:
            paired.append(r)
    assert len(rows) == len(groups)*14, 'Unexpected duplicate or missing candidate-trait rows'
    both = [r for r in paired if min(number(r,'susie_pip'),number(r,'finemap_pip'))>.1]
    high = [r for r in paired if min(number(r,'susie_pip'),number(r,'finemap_pip'))>=.5]
    three = [r for r in both if (number(r,'same_trait_gwfm_pip') or 0)>.1]
    named = [r for r in rows if set(r['variant'].split(';')) & NAMED]
    overview = []
    for vk, entries in groups.items():
        pair = [r for r in entries if r['paired_min_pip_for_sort_only']!='']
        if pair:
            best = max(pair,key=lambda r:r['paired_min_pip_for_sort_only'])
        else:
            best = max(entries,key=lambda r:(
                max(number(r,'susie_pip') if number(r,'susie_pip') is not None else -1,
                    number(r,'finemap_pip') if number(r,'finemap_pip') is not None else -1),
                number(r,'same_trait_gwfm_pip') or -1))
        overview.append({
            'variant':best['variant'], 'variant_key':vk,
            'traits_with_both_method_results':len(pair),
            'traits_both_pip_gt_0_1':';'.join(r['trait'] for r in pair if r['paired_min_pip_for_sort_only']>.1),
            'traits_both_pip_ge_0_5':';'.join(r['trait'] for r in pair if r['paired_min_pip_for_sort_only']>=.5),
            'best_paired_trait_or_available_trait':best['trait'],
            'susie_pip':best.get('susie_pip',''), 'finemap_pip':best.get('finemap_pip',''),
            'same_trait_gwfm_pip':best.get('same_trait_gwfm_pip',''),
            'same_trait_gwfm_rhat':best.get('same_trait_gwfm_rhat',''),
            'susie_converged':best.get('susie_converged',''),
            'susie_causal_limit':best.get('susie_causal_limit',''),
            'susie_boundary':best.get('susie_boundary',''),
            'rss_mismatch_status':best.get('rss_mismatch_status',''),
            'rss_mismatch_s':best.get('rss_mismatch_s',''),
            'finemap_k10_credible_file_posterior':best['finemap_k10_credible_file_posterior'],
            'finemap_k10_limit_flag':best['finemap_k10_limit_flag'],
            'top_re2g_gene':best.get('top_re2g_gene',''),
            'locus_id':best.get('locus_id',''),
            'min_local_pip_for_sort_only':best['paired_min_pip_for_sort_only'],
            'execution':best['execution'],
        })
    overview.sort(key=lambda r:float(r['min_local_pip_for_sort_only']) if r['min_local_pip_for_sort_only']!='' else -1, reverse=True)
    both.sort(key=lambda r:r['paired_min_pip_for_sort_only'],reverse=True)
    named.sort(key=lambda r:(r['variant'], -(r['paired_min_pip_for_sort_only'] if r['paired_min_pip_for_sort_only']!='' else -1)))
    write(args.root/'candidate_overview.tsv',overview)
    write(args.root/'named_candidate_trait_results.tsv',named)
    write(args.root/'local_methods_both_supported.tsv',both)
    counts = {'candidate_trait_rows':len(rows),'paired_candidate_trait_rows':len(paired),
              'unique_candidates_with_paired_results':len({r['variant_key'] for r in paired}),
              'both_gt_0_1_rows':len(both),'both_gt_0_1_unique':len({r['variant_key'] for r in both}),
              'both_ge_0_5_rows':len(high),'both_ge_0_5_unique':len({r['variant_key'] for r in high}),
              'all_three_gt_0_1_rows':len(three),'all_three_gt_0_1_unique':len({r['variant_key'] for r in three}),
              'both_support_susie_nonconverged':sum(r['susie_converged']!='TRUE' for r in both),
              'both_support_boundary_flag':sum(r['susie_boundary']=='TRUE' for r in both),
              'both_support_causal_limit_flag':sum(r['susie_causal_limit']=='TRUE' for r in both),
              'both_support_finemap_k10_flag':sum(r['finemap_k10_limit_flag'] is True for r in both),
              'both_support_rss_status':dict(Counter(r['rss_mismatch_status'] for r in both))}
    (args.root/'candidate_summary.json').write_text(json.dumps(counts,indent=2)+'\n')
    print(json.dumps(counts,indent=2))
    print('NAMED BEST PAIRED RESULTS')
    for r in overview:
        if set(r['variant'].split(';')) & NAMED:
            print(json.dumps(r))


if __name__ == '__main__':
    main()
