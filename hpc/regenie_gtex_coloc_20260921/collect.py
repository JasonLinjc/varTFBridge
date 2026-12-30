#!/usr/bin/env python3
"""Collect the completed 14-trait coloc run without exporting bulk detail."""
import argparse
import json
from pathlib import Path

import pandas as pd


def main(root):
    design = json.loads((root/'metadata/design.json').read_text())
    summaries, candidates = [], []
    for trait in design['traits']:
        d = root/'results'/trait
        if not (d/'success').exists():
            raise RuntimeError(f'{trait} is incomplete')
        summaries.append(pd.read_csv(d/'coloc_summary.tsv',sep='\t'))
        candidates.append(pd.read_csv(d/'candidate_support.tsv',sep='\t'))
    summary = pd.concat(summaries,ignore_index=True)
    support = pd.concat(candidates,ignore_index=True)
    pairs = pd.read_csv(root/'metadata/pairs.tsv',sep='\t')
    queries = pd.read_csv(root/'metadata/queries.tsv',sep='\t')
    expected = sum(pairs.loc[pairs.locus.eq(q.locus),'gene_id'].nunique()
                   for q in queries.itertuples()) * 2 * len(design['traits'])
    assert len(summary) == expected, (len(summary), expected)
    assert not summary.comparison_id.duplicated().any()
    summary.to_csv(root/'results/coloc_summary_all.tsv',sep='\t',index=False)
    combined = support.merge(summary,on=['comparison_id','gene'],how='left',validate='many_to_one')
    combined.to_csv(root/'results/candidate_support_all.tsv',sep='\t',index=False)
    primary = combined.loc[combined.half_window_bp.eq(500000)].copy()
    broad = combined.loc[combined.half_window_bp.eq(1000000),['trait','locus','gene','tissue','variant','PP.H4','H4_p12_1e_6','candidate_conditional_H4_posterior']].rename(columns={
        'PP.H4':'H4_1Mb','H4_p12_1e_6':'H4_conservative_1Mb',
        'candidate_conditional_H4_posterior':'candidate_conditional_1Mb'})
    primary = primary.merge(broad,on=['trait','locus','gene','tissue','variant'],how='left',validate='one_to_one')
    primary['robust_regional_coloc_both_windows'] = primary.H4_p12_1e_6.ge(.8) & primary.H4_conservative_1Mb.ge(.8)
    primary = primary.sort_values(['robust_regional_coloc_both_windows','H4_p12_1e_6','candidate_conditional_H4_posterior'],ascending=False)
    primary.to_csv(root/'results/ranked_candidate_comparisons.tsv',sep='\t',index=False)
    cols=['variant','gene','trait','tissue','crispr_status','PP.H4','H4_p12_1e_6','H4_1Mb','H4_conservative_1Mb',
          'candidate_in_shared','candidate_conditional_H4_posterior','candidate_conditional_1Mb',
          'top_shared_rsid','n_common','eqtl_coverage','status','robust_regional_coloc_both_windows']
    primary.head(40)[cols].to_csv(root/'results/top40_candidate_comparisons.tsv',sep='\t',index=False)
    qc = [json.loads(p.read_text()) for p in (root/'qc').glob('gwas_*.json')]
    eqtl_qc = [json.loads(p.read_text()) for p in (root/'qc').glob('eqtl_*.json')]
    status = dict(traits_completed=len(summaries),unique_comparisons=len(summary),
        tested=int(summary.status.eq('tested').sum()),status_counts=summary.status.value_counts().to_dict(),
        primary_strong_H4=int((summary.half_window_bp.eq(500000)&summary['PP.H4'].ge(.8)).sum()),
        primary_conservative_strong=int((summary.half_window_bp.eq(500000)&summary.H4_p12_1e_6.ge(.8)).sum()),
        variants=combined.variant.nunique(),genes=combined.gene.nunique(),
        reference_failed_gwas_rows=sum(x.get('reference_failed_rows',0) for x in qc),
        reference_failed_eqtl_rows=sum(x.get('reference_failed_rows',0) for x in eqtl_qc),
        expected_comparisons=expected,eqtl_queries_completed=len(eqtl_qc),
        comparisons_with_prior_adjustment=int(summary.prior_adjustment.fillna(False).sum()),
        method='Official R coloc.abf; single-signal assumption; not final multi-signal validation')
    (root/'results/summary.json').write_text(json.dumps(status,indent=2)+'\n')
    lines = ['# Current REGENIE × GTEx v8 colocalization', '',
        f"Completed all {len(summaries)} erythroid traits: {len(summary):,} gene–tissue–trait–window comparisons, of which {status['tested']:,} had at least 50 shared variants.", '',
        'Eight shortlisted loci, nine candidate variants and 36 genes, including alternative CRISPR-tested genes. This is an initial shortlist analysis, not a genome-wide coloc screen.', '',
        '## Method', '',
        '- Official R coloc.abf, beta and SE from REGENIE 2025-08-06 and GTEx v8 imported/harmonized summary statistics.',
        '- Full regional additive statistics; no GWAS P-value or fine-mapping PIP filter.',
        '- hg38 reference-allele validation and bcftools normalization, matching chromosome/position/REF/ALT, including compatible indels.',
        '- Primary ±500 kb and sensitivity ±1 Mb windows around the locus anchor. KCNN4 candidates share one analysis.',
        '- Quantitative phenotype SD estimated from regional SE, MAF and per-variant N, with separate estimates for GWAS and eQTL.',
        '- Requested p1=p2=1e-4 and p12=1e-6, 1e-5, 1e-4; effective priors and any automatic package adjustments are reported for every comparison.',
        '- H0–H4, shared conditional variant posterior, candidate presence, 95% shared sets and input coverage are retained.', '',
        '## Interpretation limits', '',
        'This is a single-causal-signal analysis. High H4 is regional evidence, and candidate-specific support must be checked separately. It does not resolve outstanding GWAS RSS/LD diagnostics or replace multi-signal colocalization. The 14 traits and overlapping windows are correlated, not independent replications. GTEx bulk tissues are not purified erythroid progenitors; absent eQTL coverage is not a negative mechanism test.', '',
        '## Outputs on HPC', '',
        '- `coloc_summary_all.tsv`: all comparisons, including missing/insufficient-data states.',
        '- `candidate_support_all.tsv`: each nominated variant with regional and exact-variant evidence.',
        '- `ranked_candidate_comparisons.tsv`: primary windows linked to wider-window sensitivity.',
        '- `top40_candidate_comparisons.tsv`: small review subset, not 40 independent mechanisms.',
        '- Per-trait `shared_variant_details.tsv.gz`: all shared variants and their conditional posterior.', '',
        'Sources: [coloc input guidance](https://chr1swallace.github.io/coloc/articles/a02_data.html), [eQTL Catalogue access and allele definitions](https://www.ebi.ac.uk/eqtl/Data_access/).', '']
    (root/'results/README.md').write_text('\n'.join(lines))
    print(json.dumps(status,indent=2))


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    main(p.parse_args().root)
