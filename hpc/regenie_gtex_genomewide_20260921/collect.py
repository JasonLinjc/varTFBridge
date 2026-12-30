#!/usr/bin/env python3
"""Collect FOODIE-first and complete genome-wide results, with coverage accounting."""
import argparse
import gzip
import json
from pathlib import Path

import pandas as pd
import polars as pl

from common import TISSUES, save_json


def combine_coverage(root, tasks, out):
    rows = []
    score_fields = ['best_gene_id','best_gene','best_tissue','best_within_comparison_joint_support',
                    'regional_H4','conservative_H4','conditional_shared_posterior']
    count_fields = ['eqtl_gene_matches','tested_gene_comparisons']
    schema = {c:pl.Float64 for c in ['best_within_comparison_joint_support','regional_H4','conservative_H4','conditional_shared_posterior']}
    schema.update({c:pl.String for c in ['best_gene_id','best_gene','best_tissue','key','source_id']})
    for task in tasks.itertuples(index=False):
        name = f'{task.trait}_chr{task.chrom}'
        a = pl.read_csv(root/'results/priority'/name/'variant_coverage.tsv.gz',separator='\t',null_values=['NA'],schema_overrides=schema)
        b = pl.read_csv(root/'results/background'/name/'variant_coverage.tsv.gz',separator='\t',null_values=['NA'],schema_overrides=schema)
        assert a['key'].equals(b['key']), name
        merged = a.hstack([b[c].alias(c+'_background') for c in score_fields+count_fields])
        use_b = pl.col('best_within_comparison_joint_support_background') > pl.col('best_within_comparison_joint_support')
        merged = merged.with_columns([pl.when(use_b).then(pl.col(c+'_background')).otherwise(pl.col(c)).alias(c) for c in score_fields])
        merged = merged.with_columns([(pl.col(c)+pl.col(c+'_background')).alias(c) for c in count_fields])
        merged = merged.drop([c+'_background' for c in score_fields+count_fields]).with_columns(
            pl.when(pl.col('tested_gene_comparisons')>0).then(pl.lit('tested_in_cis_coloc'))
            .when(pl.col('eqtl_gene_matches')>0).then(pl.lit('eqtl_match_but_insufficient_shared_variants'))
            .otherwise(pl.lit('no_usable_matching_eqtl')).alias('coverage_status'))
        destination = out/'all_variant_coverage'/f'{name}.tsv.gz'
        destination.parent.mkdir(exist_ok=True)
        with gzip.open(destination,'wb',compresslevel=3) as handle:
            merged.write_csv(handle,separator='\t')
        counts = merged.group_by('coverage_status').len().to_dicts()
        for entry in counts:
            rows.append(dict(trait=task.trait,chrom=task.chrom,status=entry['coverage_status'],variants=entry['len']))
    pd.DataFrame(rows).to_csv(out/'all_variant_coverage_counts.tsv',sep='\t',index=False)
    return rows


def main(root, phase):
    phases = ['priority'] if phase=='priority' else ['priority','background']
    out = root/'reports'/phase
    out.mkdir(parents=True,exist_ok=True)
    tasks = pd.read_csv(root/'metadata/tasks.tsv',sep='\t',dtype={'chrom':str})
    summaries, candidates = [], []
    expected = 0
    for stage in phases:
        for task in tasks.itertuples(index=False):
            directory = root/'results'/stage/f'{task.trait}_chr{task.chrom}'
            if not (directory/'success').exists():
                raise RuntimeError(f'Incomplete task: {directory}')
            for tissue in TISSUES:
                gene_path = root/'eqtl'/tissue/f'chr{task.chrom}'/'genes.tsv'
                if gene_path.exists():
                    genes = pd.read_csv(gene_path,sep='\t')
                    expected += int(genes.priority.eq(int(stage=='priority')).sum()) * 2
            table = pd.read_csv(directory/'summary.tsv',sep='\t')
            if len(table): summaries.append(table)
            table = pd.read_csv(directory/'foodie_candidates.tsv.gz',sep='\t')
            if len(table): candidates.append(table)
    summary = pd.concat(summaries,ignore_index=True)
    assert len(summary)==expected, (len(summary),expected)
    assert not summary.comparison_id.duplicated().any()
    summary.to_csv(out/'all_gene_comparisons.tsv.gz',sep='\t',index=False)
    candidate = pd.concat(candidates,ignore_index=True)
    assert not candidate.duplicated(['comparison_id','variant_key']).any()
    joined = candidate.merge(summary,on='comparison_id',how='left',validate='many_to_one')
    joined.to_csv(out/'foodie702_all_comparisons.tsv.gz',sep='\t',index=False)
    full = joined.loc[joined.window.eq('full_cis')].copy()
    narrow = joined.loc[joined.window.eq('tss_500kb'),['trait','tissue','gene_id','variant_key','PP.H4','H4_conservative','candidate_in_window','conditional_H4_posterior']].rename(columns={
        'PP.H4':'sensitivity_H4','H4_conservative':'sensitivity_conservative_H4',
        'candidate_in_window':'candidate_in_sensitivity_window','conditional_H4_posterior':'sensitivity_conditional_H4_posterior'})
    full = full.merge(narrow,on=['trait','tissue','gene_id','variant_key'],how='left',validate='one_to_one')
    full['prior_robust_full_cis'] = full.H4_conservative.ge(.8)
    full['exact_candidate_support_full_cis'] = full.prior_robust_full_cis & full.conditional_H4_posterior.ge(.5)
    full['exact_candidate_support_both_windows'] = full.exact_candidate_support_full_cis & full.candidate_in_sensitivity_window.eq(True) & full.sensitivity_conservative_H4.ge(.8) & full.sensitivity_conditional_H4_posterior.ge(.5)
    full = full.sort_values(['H4_conservative','conditional_H4_posterior'],ascending=False)
    full.to_csv(out/'foodie702_ranked_full_cis.tsv.gz',sep='\t',index=False)
    fields = ['variant_key','gwfm_ids','gene','gene_id','trait','tissue','linked_gene','PP.H4','H4_conservative',
        'conditional_H4_posterior','candidate_in_shared','candidate_in_sensitivity_window',
        'sensitivity_conservative_H4','sensitivity_conditional_H4_posterior','top_shared_rsid',
        'exact_candidate_support_full_cis','exact_candidate_support_both_windows']
    full.head(40)[fields].to_csv(out/'foodie_top40.tsv',sep='\t',index=False)
    coverage = pd.read_csv(root/'metadata/candidates.tsv',sep='\t')
    groups = {k:g for k,g in full.groupby('variant_key')}
    counts = []
    for row in coverage.itertuples(index=False):
        group = groups.get(row.variant_key,pd.DataFrame())
        counts.append(dict(variant_key=row.variant_key,comparisons=len(group),
            tested=int(group.status.eq('tested').sum()) if len(group) else 0,
            candidate_in_shared=int(group.candidate_in_shared.eq(True).sum()) if len(group) else 0,
            prior_robust_exact_contexts=int(group.exact_candidate_support_full_cis.sum()) if len(group) else 0,
            status='evaluated_available_cis_genes' if len(group) else 'no_available_cis_or_linked_gtEx_gene'))
    coverage = coverage.merge(pd.DataFrame(counts),on='variant_key',validate='one_to_one')
    assert len(coverage)==702
    coverage.to_csv(out/'foodie702_coverage.tsv',sep='\t',index=False)
    primary = summary.loc[summary.window.eq('full_cis')].copy()
    primary.sort_values('H4_conservative',ascending=False).head(40).to_csv(out/'genomewide_top40_gene_comparisons.tsv',sep='\t',index=False)
    report = dict(phase=phase,traits=tasks.trait.nunique(),tissues=TISSUES,
        expected_comparisons=expected,comparisons=len(summary),tested=int(summary.status.eq('tested').sum()),
        primary_gene_trait_tissue_comparisons=len(primary),genes=primary.gene_id.nunique(),
        primary_H4_ge_0_8=int(primary['PP.H4'].ge(.8).sum()),primary_conservative_H4_ge_0_8=int(primary.H4_conservative.ge(.8).sum()),
        foodie_variants_accounted=702,foodie_variants_with_shared_eqtl=int(coverage.candidate_in_shared.gt(0).sum()),
        foodie_variants_with_prior_robust_exact_context=int(coverage.prior_robust_exact_contexts.gt(0).sum()),
        caveat='Single-signal exploratory results; priors, windows and candidate coverage must be reviewed; not proof of causal mechanisms')
    if phase=='all':
        counts = combine_coverage(root,tasks,out)
        report['variant_trait_rows_accounted'] = sum(x['variants'] for x in counts)
        gwas_qc = [json.loads((root/'gwas'/t/'qc.json').read_text()) for t in tasks.trait.unique()]
        report['source_exclusion_counts'] = {x['trait']:x['counts'] for x in gwas_qc}
    save_json(out/'summary.json',report)
    (out/'success').write_text('All expected phase tasks collected and FOODIE variants accounted for.\n')
    print(json.dumps(report,indent=2),flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--phase',choices=['priority','all'],required=True)
    a = p.parse_args()
    main(a.root,a.phase)
