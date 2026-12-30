#!/usr/bin/env python3
"""Read-only, chunked audit of the completed MCH hg19 control; JSON to stdout."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
import pandas as pd


def main(root):
    prefix = root / 'results/MCH_hg19'
    skept = pd.read_csv(str(prefix) + '.skepticalSNPs', sep=r'\s+',
                        names=['index', 'Name'])
    skeptical = set(skept.Name)
    counts = Counter()
    groups = {}
    selected = []
    chrom = Counter()
    blocks = Counter()
    pip_sum = 0.0
    nonfinite_rows = []
    block_ranges = {}
    ref_reader = pd.read_csv(root / 'references/hg19/snp.info', sep=r'\s+',
                             chunksize=250000)
    for df in pd.read_csv(str(prefix) + '.snpRes', sep=r'\s+', chunksize=250000):
        ref = next(ref_reader)
        counts['rows'] += len(df)
        counts['reference_index_mismatch'] += int((df.Index.to_numpy() != ref.Index.to_numpy()+1).sum())
        counts['reference_id_mismatch'] += int((df.Name.to_numpy() != ref.ID.to_numpy()).sum())
        counts['reference_position_mismatch'] += int((df.Position.to_numpy() != ref.PhysPos.to_numpy()).sum())
        counts['reference_chrom_mismatch'] += int((df.Chrom.to_numpy() != ref.Chrom.to_numpy()).sum())
        same = (df.A1.to_numpy() == ref.A1.to_numpy()) & (df.A2.to_numpy() == ref.A2.to_numpy())
        flip = (df.A1.to_numpy() == ref.A2.to_numpy()) & (df.A2.to_numpy() == ref.A1.to_numpy())
        counts['reference_allele_pair_mismatch'] += int((~(same | flip)).sum())
        expected = np.where(same, ref.A1Freq, 1-ref.A1Freq)
        counts['reference_frequency_difference_gt_1e_5'] += int((np.abs(df.A1Frq.to_numpy()-expected)>1e-5).sum())
        for col in ['PIP', 'A1Effect', 'SE', 'VarExplained', 'GelmanRubin_R']:
            counts['nonfinite_' + col] += int((~np.isfinite(df[col])).sum())
        nonfinite_rows.extend(df.loc[~np.isfinite(df.GelmanRubin_R),
                                     ['Name','PIP','A1Effect']].to_dict('records'))
        counts['pip_out_of_range'] += int((~df.PIP.between(0, 1)).sum())
        counts['negative_se'] += int((df.SE < 0).sum())
        counts['invalid_position'] += int((df.Position <= 0).sum())
        pip_sum += df.PIP.sum()
        bad = df.Name.isin(skeptical)
        counts['skeptical_found'] += int(bad.sum())
        counts['skeptical_nonzero_pip_or_effect'] += int((bad & ((df.PIP != 0) | (df.A1Effect != 0))).sum())
        chrom.update(df.loc[bad, 'Chrom'].astype(str))
        blocks.update(ref.loc[bad.to_numpy(), 'Block'].astype(str))
        for block, sub in ref.loc[bad.to_numpy()].groupby('Block'):
            key = str(block)
            prev = block_ranges.get(key, [int(sub.Chrom.iloc[0]), int(sub.PhysPos.min()), int(sub.PhysPos.max())])
            block_ranges[key] = [prev[0], min(prev[1], int(sub.PhysPos.min())), max(prev[2], int(sub.PhysPos.max()))]
        counts['skeptical_maf_le_0_01'] += int((bad & (np.minimum(df.A1Frq, 1-df.A1Frq) <= .01)).sum())
        counts['skeptical_indel'] += int((bad & ((df.A1.str.len()!=1) | (df.A2.str.len()!=1))).sum())
        for threshold in [.01, .1, .5, .9, .95, .99]:
            mask = df.PIP >= threshold
            counts[f'pip_ge_{threshold}'] += int(mask.sum())
            counts[f'pip_ge_{threshold}_rhat_gt_1_2'] += int((mask & (df.GelmanRubin_R > 1.2)).sum())
            counts[f'pip_ge_{threshold}_rhat_gt_1_1'] += int((mask & (df.GelmanRubin_R > 1.1)).sum())
            counts[f'pip_ge_{threshold}_rhat_nonfinite'] += int((mask & ~np.isfinite(df.GelmanRubin_R)).sum())
        selected.append(df.loc[(df.PIP >= .1) | bad].copy())
    if next(ref_reader, None) is not None:
        raise ValueError('Extra reference rows')
    selected = pd.concat(selected, ignore_index=True)
    selected['skeptical'] = selected.Name.isin(skeptical)
    for name in ['parRes', 'parSetRes']:
        p = pd.read_csv(str(prefix) + '.' + name, sep=r'\s+')
        groups[name] = dict(rows=len(p), rhat_gt_1_2=int((p.GelmanRubin_R > 1.2).sum()),
                            max_rhat=float(p.GelmanRubin_R.max()),
                            worst=p.nlargest(8, 'GelmanRubin_R').to_dict('records'))
    cs = pd.read_csv(str(prefix) + '.lcs', sep=r'\s+')
    members = set(','.join(cs.SNP).split(','))
    nonfinite_ids = {row['Name'] for row in nonfinite_rows}
    cs_nonfinite = cs.SNP.map(lambda value: bool(set(value.split(',')) & nonfinite_ids))
    cs_summary = dict(sets=len(cs), singleton=int((cs.Size == 1).sum()),
                      sets_with_unconverged_snps=int((cs.NumUnconvgSNPs > 0).sum()),
                      sets_with_nonfinite_rhat=int(cs_nonfinite.sum()),
                      sets_flagged_including_nonfinite=int(((cs.NumUnconvgSNPs > 0) | cs_nonfinite).sum()),
                      unconverged_memberships=int(cs.NumUnconvgSNPs.sum()),
                      singleton_with_unconverged=int(((cs.Size == 1) & (cs.NumUnconvgSNPs > 0)).sum()),
                      unique_members=len(members), skeptical_members=len(members & skeptical),
                      size_quantiles=cs.Size.quantile([0, .5, .9, .99, 1]).to_dict(),
                      largest=cs.nlargest(5, 'Size').drop(columns='SNP').to_dict('records'))
    wanted = set(selected.Name)
    marginal = []
    for df in pd.read_csv(root / 'imputed/MCH.imputed.ma', sep=r'\s+', chunksize=250000):
        marginal.append(df.loc[df.SNP.isin(wanted)].copy())
    ma = pd.concat(marginal, ignore_index=True).rename(columns={'A1':'input_A1', 'A2':'input_A2'})
    merged = selected.merge(ma, left_on='Name', right_on='SNP', how='left', validate='one_to_one')
    same = (merged.A1 == merged.input_A1) & (merged.A2 == merged.input_A2)
    flip = (merged.A1 == merged.input_A2) & (merged.A2 == merged.input_A1)
    counts['selected_missing_imputed_input'] = int(merged.SNP.isna().sum())
    counts['selected_input_allele_mismatch'] = int((~(same | flip)).sum())
    aligned_freq = np.where(same, merged.freq, 1-merged.freq)
    counts['selected_output_input_frequency_difference_gt_1e_5'] = int((np.abs(merged.A1Frq-aligned_freq)>1e-5).sum())
    merged['aligned_marginal_beta'] = np.where(same, merged.b, -merged.b)
    merged['marginal_abs_z'] = (merged.b/merged.se).abs()
    merged['joint_to_marginal_ratio'] = merged.A1Effect.abs()/merged.b.abs().replace(0, np.nan)
    high = merged.loc[merged.PIP >= .9].copy()
    effects = dict(high_pip_n=len(high),
                   high_pip_marginal_genomewide_sig=int((high.p < 5e-8).sum()),
                   high_pip_rhat_pass_genomewide_sig=int(((high.p < 5e-8) & (high.GelmanRubin_R <= 1.2)).sum()),
                   high_pip_sign_agreement=int((high.A1Effect*high.aligned_marginal_beta > 0).sum()),
                   high_pip_ratio_gt_10=int((high.joint_to_marginal_ratio > 10).sum()),
                   high_pip_effect_quantiles=high.A1Effect.abs().quantile([0,.5,.9,.99,1]).to_dict(),
                   skeptical_marginal_genomewide_sig=int((merged.skeptical & (merged.p < 5e-8)).sum()))
    keep = ['Name','Chrom','Position','A1','A2','A1Frq','A1Effect','PIP','GelmanRubin_R',
            'aligned_marginal_beta','marginal_abs_z','joint_to_marginal_ratio']
    report = dict(root=str(root), counts=dict(counts), pip_sum=pip_sum,
                  skeptical_by_chrom=dict(chrom), skeptical_top_blocks=blocks.most_common(12),
                  skeptical_top_block_coordinate_ranges={b: block_ranges[b] for b, n in blocks.most_common(12)},
                  nonfinite_rhat_rows=nonfinite_rows,
                  convergence=groups, credible_sets=cs_summary, effects=effects,
                  high_pip_largest_effects=high.assign(abs_effect=high.A1Effect.abs()).nlargest(12,'abs_effect')[keep].to_dict('records'),
                  high_pip_worst_rhat=high.nlargest(10,'GelmanRubin_R')[keep].to_dict('records'))
    report['positive_control_rows'] = merged.loc[merged.Name.isin(['rs855791','rs112233623','rs34029390']), keep].to_dict('records')
    def clean(value):
        if isinstance(value, dict):
            return {k: clean(v) for k, v in value.items()}
        if isinstance(value, (list, tuple)):
            return [clean(v) for v in value]
        if isinstance(value, float) and not np.isfinite(value):
            return None
        return value
    print(json.dumps(clean(report), indent=2, allow_nan=False), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    main(parser.parse_args().root)
