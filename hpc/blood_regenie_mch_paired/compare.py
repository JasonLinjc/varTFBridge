#!/usr/bin/env python3
"""Compare the paired SNP-level outputs without conflating gene labels."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def main(root):
    status = {build: (root / 'status' / f'{build}.complete').exists() for build in ['hg19', 'hg38']}
    if not all(status.values()):
        (root / 'qc' / 'paired_comparison.json').write_text(json.dumps({'complete': False, 'arms': status}, indent=2))
        raise SystemExit('Both pilot arms must complete before comparison')
    cols = ['Index', 'Name', 'A1', 'A2', 'PIP', 'A1Effect', 'GelmanRubin_R', 'Position']
    summary = dict(complete=True, matched_rows=0, identical_names_and_alleles=True,
                   max_abs_pip_difference=0., max_abs_posterior_effect_difference=0.,
                   hg19_high_pip=0, hg38_high_pip=0, both_high_pip=0,
                   pip_difference_gt_0_001=0, pip_difference_gt_0_05=0,
                   hg38_output_position_mismatches=0, hg38_unmapped_output_rows=0,
                   hg38_unmapped_high_pip_rows=0, hg19_high_pip_rhat_gt_1_2=0,
                   hg38_high_pip_rhat_gt_1_2=0)
    # Output Index is one-based; reference Index is zero-based. Check this
    # explicitly instead of comparing positions to already-transformed output.
    ref = pd.read_csv(root / 'references/hg38/snp.info', sep=r'\s+',
                      usecols=['Index', 'PhysPos'], dtype='int64')
    if not np.array_equal(ref.Index.to_numpy(), np.arange(len(ref))):
        raise ValueError('Unexpected reference index convention')
    reference_positions = ref.PhysPos.to_numpy()
    details = []
    with pd.read_csv(root / 'results/MCH_hg19.snpRes', sep=r'\s+', usecols=cols, chunksize=250000) as a_reader, \
         pd.read_csv(root / 'results/MCH_hg38.snpRes', sep=r'\s+', usecols=cols, chunksize=250000) as b_reader:
        for a in a_reader:
            b = next(b_reader)
            if not a[['Index', 'Name', 'A1', 'A2']].equals(b[['Index', 'Name', 'A1', 'A2']]):
                raise ValueError('Output SNP universe/order/alleles differ; no implicit rowwise comparison')
            if not (np.isfinite(a.PIP).all() and np.isfinite(b.PIP).all()
                    and a.PIP.between(0, 1).all() and b.PIP.between(0, 1).all()):
                raise ValueError('Nonfinite or out-of-range PIPs')
            d = b.PIP - a.PIP
            expected_pos = reference_positions[b.Index.to_numpy() - 1]
            summary['hg38_output_position_mismatches'] += int((expected_pos != b.Position.to_numpy()).sum())
            summary['hg38_unmapped_output_rows'] += int((b.Position <= 0).sum())
            summary['hg38_unmapped_high_pip_rows'] += int(((b.Position <= 0) & (b.PIP >= .9)).sum())
            summary['hg19_high_pip_rhat_gt_1_2'] += int(((a.PIP >= .9) & (a.GelmanRubin_R > 1.2)).sum())
            summary['hg38_high_pip_rhat_gt_1_2'] += int(((b.PIP >= .9) & (b.GelmanRubin_R > 1.2)).sum())
            summary['matched_rows'] += len(a)
            summary['max_abs_pip_difference'] = max(summary['max_abs_pip_difference'], float(d.abs().max()))
            summary['max_abs_posterior_effect_difference'] = max(summary['max_abs_posterior_effect_difference'], float((b.A1Effect-a.A1Effect).abs().max()))
            summary['hg19_high_pip'] += int((a.PIP >= .9).sum())
            summary['hg38_high_pip'] += int((b.PIP >= .9).sum())
            summary['both_high_pip'] += int(((a.PIP >= .9) & (b.PIP >= .9)).sum())
            summary['pip_difference_gt_0_001'] += int((d.abs() > .001).sum())
            summary['pip_difference_gt_0_05'] += int((d.abs() > .05).sum())
            mask = (a.PIP >= .1) | (b.PIP >= .1) | (d.abs() > .01)
            detail = a.loc[mask, ['Name', 'A1', 'A2', 'PIP', 'A1Effect', 'GelmanRubin_R']].copy()
            detail.columns = ['snp', 'a1', 'a2', 'hg19_pip', 'hg19_effect', 'hg19_rhat']
            detail['hg38_pip'] = b.loc[mask, 'PIP']
            detail['hg38_effect'] = b.loc[mask, 'A1Effect']
            detail['hg38_rhat'] = b.loc[mask, 'GelmanRubin_R']
            detail['delta_pip'] = d.loc[mask]
            details.append(detail)
        if next(b_reader, None) is not None:
            raise ValueError('Output lengths differ')
    for build in ['hg19', 'hg38']:
        summary[f'{build}_parameters'] = (root / 'results' / f'MCH_{build}.parRes').read_text()
        summary[f'{build}_credible_sets'] = (root / 'results' / f'MCH_{build}.lcsRes').read_text()
        skeptical = root / 'results' / f'MCH_{build}.skepticalSNPs'
        summary[f'{build}_skeptical_snps'] = len(skeptical.read_text().splitlines()) if skeptical.exists() else None
    summary['interpretation'] = 'Technical coordinate-only control, not an archived-PIP reproduction target. Position=0 rows require exclusion from coordinate-based annotation. Inspect MCMC and skeptical SNP diagnostics before declaring the scientific outputs usable.'
    metadata = root / 'run_metadata/submission.json'
    if metadata.exists():
        execution = json.loads(metadata.read_text())
        if execution.get('harmonization'):
            summary['harmonization'] = execution['harmonization']
            summary['raw_allele_coding'] = 'Both raw SNP tables use fixed hg19 LD allele coding; use MCH_hg38.forward.snpRes.gz for resolved hg38-forward alleles. Export is not convergence filtering.'
        if 'hg38_threads' in execution:
            summary['execution_threads'] = {b: execution.get(f'{b}_threads') for b in ['hg19', 'hg38']}
            if execution.get('hg19_threads') != execution.get('hg38_threads'):
                summary['interpretation'] = 'User-requested unequal thread counts: this is not a strictly thread-matched coordinate-only experiment. PIP differences can include stochastic execution differences and are not attributable solely to genome build. Position=0 rows require exclusion from coordinate annotation. Review MCMC/skeptical-SNP diagnostics before scientific use.'
    summary['technical_checks'] = {
        'hg38_output_positions_match_reference': summary['hg38_output_position_mismatches'] == 0,
        'reported_pips_identical': summary['max_abs_pip_difference'] == 0,
        'pip_difference_above_0_05_requires_review': summary['pip_difference_gt_0_05'] > 0,
        'all_rows_coordinate_ready': summary['hg38_unmapped_output_rows'] == 0,
    }
    pd.concat(details, ignore_index=True).to_csv(root / 'qc' / 'paired_high_pip_comparison.tsv', sep='\t', index=False)
    (root / 'qc' / 'paired_comparison.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    main(p.parse_args().root)
