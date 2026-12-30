#!/usr/bin/env python3
"""Read-only investigation of MCH unstable LD blocks; emits JSON to stdout."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd


def progress(message):
    print(message, file=sys.stderr, flush=True)


def subset(path, key, wanted):
    parts = []
    for chunk in pd.read_csv(path, sep=r'\s+', chunksize=250000):
        hit = chunk.loc[chunk[key].isin(wanted)]
        if len(hit):
            parts.append(hit.copy())
    return pd.concat(parts, ignore_index=True)


def quantiles(values):
    return values.quantile([0,.01,.5,.99,1]).to_dict()


def clean(value):
    if isinstance(value, dict):
        return {k: clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def align(frame, suffix):
    same = (frame.A1 == frame['A1'+suffix]) & (frame.A2 == frame['A2'+suffix])
    flip = (frame.A1 == frame['A2'+suffix]) & (frame.A2 == frame['A1'+suffix])
    frame['valid'+suffix] = same | flip
    frame['b_aligned'+suffix] = np.where(same, frame['b'+suffix], -frame['b'+suffix])
    frame['f_aligned'+suffix] = np.where(same, frame['freq'+suffix], 1-frame['freq'+suffix])


def main(root):
    skept = set(pd.read_csv(root/'results/MCH_hg19.skepticalSNPs', sep=r'\s+', header=None)[1])
    ldinfo = pd.read_csv(root/'references/hg19/ldm.info', sep=r'\s+')
    targets = {369,370,371,617,618,619}
    target_parts = []
    summaries = []
    progress('Reading reference and block-wide skeptical rates')
    for ref in pd.read_csv(root/'references/hg19/snp.info', sep=r'\s+', chunksize=250000):
        ref['skeptical'] = ref.ID.isin(skept)
        for block, part in ref.groupby('Block'):
            summaries.append(dict(Block=int(block), n=len(part), chrom=int(part.Chrom.iloc[0]),
                                  start=int(part.PhysPos.min()), end=int(part.PhysPos.max()),
                                  skeptical=int(part.skeptical.sum())))
        target_parts.append(ref.loc[ref.Block.isin(targets)].copy())
    all_blocks = pd.DataFrame(summaries).groupby('Block', as_index=False).agg(
        n=('n','sum'), chrom=('chrom','first'), start=('start','min'), end=('end','max'), skeptical=('skeptical','sum'))
    all_blocks['skeptical_rate'] = all_blocks.skeptical/all_blocks.n
    all_blocks['size_rank'] = all_blocks.n.rank(ascending=False, method='min').astype(int)
    ref = pd.concat(target_parts, ignore_index=True).rename(columns={'N':'LD_N'})
    ids = set(ref.ID)
    progress('Reading fitted input for six blocks')
    imp = subset(root/'imputed/MCH.imputed.ma','SNP',ids)
    progress('Reading pre-imputation input for six blocks')
    original = subset(root/'input_ma/MCH.gwas.ma','SNP',ids)
    df = ref.merge(imp, left_on='ID',right_on='SNP', suffixes=('', '_imp'), validate='one_to_one')
    df = df.rename(columns={c:c+'_imp' for c in ['b','se','freq','p','N']})
    original = original.rename(columns={c:c+'_orig' for c in original.columns if c!='SNP'})
    df = df.merge(original,on='SNP',how='left',validate='one_to_one')
    align(df,'_imp')
    align(df,'_orig')
    df['orig_present'] = df.N_orig.notna()
    df['af_diff'] = (df.f_aligned_imp-df.A1Freq).abs()
    df['maf'] = np.minimum(df.freq_imp,1-df.freq_imp)
    df['indel'] = (df.A1.str.len()!=1) | (df.A2.str.len()!=1)
    df['palindromic'] = df.A1+df.A2
    df['palindromic'] = df.palindromic.isin(['AT','TA','CG','GC'])
    df['abs_z'] = (df.b_imp/df.se_imp).abs()
    df['var_y_proxy'] = 2*df.freq_imp*(1-df.freq_imp)*(df.N_imp*df.se_imp**2+df.b_imp**2)
    df['original_beta_changed'] = df.orig_present & ~np.isclose(df.b_aligned_imp,df.b_aligned_orig,rtol=2e-5,atol=1e-9)
    progress('Reading hg19 posterior for six blocks')
    post = subset(root/'results/MCH_hg19.snpRes','Name',ids)
    df = df.merge(post[['Name','PIP','GelmanRubin_R']],left_on='ID',right_on='Name',validate='one_to_one')
    report = dict(root=str(root), block_overview=all_blocks.loc[all_blocks.Block.isin(targets)].to_dict('records'),
                  largest_blocks=all_blocks.nlargest(12,'n').to_dict('records'),
                  top_skeptical_blocks=all_blocks.nlargest(12,'skeptical').to_dict('records'),
                  groups={}, regional_bins={}, examples={}, previous_runs={})
    for block, sub in df.groupby('Block'):
        for status, part in [('all',sub),('skeptical',sub.loc[sub.skeptical]),('not_skeptical',sub.loc[~sub.skeptical])]:
            report['groups'][f'{block}:{status}'] = dict(n=len(part),
                missing_fitted_input=int(part.N_imp.isna().sum()),
                input_allele_mismatch=int((~part.valid_imp).sum()),
                original_allele_mismatch=int((part.orig_present & ~part.valid_orig).sum()),
                absent_preimputation=int((~part.orig_present).sum()),
                original_beta_changed=int(part.original_beta_changed.sum()),
                maf_le_0_01=int((part.maf<=.01).sum()), indels=int(part.indel.sum()),
                palindromic=int(part.palindromic.sum()), af_diff_gt_0_1=int((part.af_diff>.1).sum()),
                af_diff_gt_0_2=int((part.af_diff>.2).sum()), af_diff=quantiles(part.af_diff),
                abs_z=quantiles(part.abs_z), N=quantiles(part.N_imp), var_y_proxy=quantiles(part.var_y_proxy),
                genomewide_significant=int((part.p_imp<5e-8).sum()),
                pip_ge_0_1=int((part.PIP>=.1).sum()), pip_ge_0_9=int((part.PIP>=.9).sum()))
        if block in [370,618]:
            bins = sub.assign(bin_start=(sub.PhysPos//1000000)*1000000).groupby('bin_start').agg(
                n=('ID','size'),skeptical=('skeptical','sum'), max_abs_z=('abs_z','max'), mean_af_diff=('af_diff','mean'))
            report['regional_bins'][str(block)] = bins.reset_index().to_dict('records')
            cols = ['ID','PhysPos','A1','A2','skeptical','PIP','A1Freq','freq_imp','af_diff','b_imp','se_imp','abs_z','orig_present','original_beta_changed']
            report['examples'][str(block)] = sub.nlargest(8,'abs_z')[cols].to_dict('records')
    for label, path in [('hg38_timed_out',root/'results/MCH_hg38.skepticalSNPs'),
                        ('hg38_32thread_cancelled',root/'recovery_hg38_20260912/results/MCH_hg38.skepticalSNPs'),
                        ('hg38_64thread_running',root/'recovery_hg38_64t_20260912/results/MCH_hg38.skepticalSNPs')]:
        if path.exists() and path.stat().st_size:
            others=set(pd.read_csv(path,sep=r'\s+',header=None)[1])
            report['previous_runs'][label] = {str(b):dict(flagged=int(s.ID.isin(others).sum()),
                overlap_hg19=int((s.ID.isin(others)&s.skeptical).sum())) for b,s in df.groupby('Block')}
    progress('Block/input audit complete')
    print(json.dumps(clean(report),indent=2,allow_nan=False),flush=True)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    main(parser.parse_args().root)
