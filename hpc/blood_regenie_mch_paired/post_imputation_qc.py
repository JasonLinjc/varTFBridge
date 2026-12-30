#!/usr/bin/env python3
"""Gate corrected fits on imputed input integrity and regional LD diagnostics."""
import argparse
from collections import Counter
import json
from pathlib import Path
import numpy as np
import pandas as pd
from investigate_strand import clean, ld_screen


def main(root, trait='MCH'):
    prep = json.loads((root/'qc/preparation.json').read_text())
    if prep.get('harmonization') != 'chain_strand_to_fixed_LD_allele_coding_v1':
        raise ValueError('Missing strand-aware preparation provenance')
    counts = Counter()
    pieces = []
    controls = {}
    references = pd.read_csv(root/'references/hg19/snp.info', sep=r'\s+', chunksize=250000)
    for ma in pd.read_csv(root/f'imputed/{trait}.imputed.ma', sep=r'\s+', chunksize=250000):
        ref = next(references)
        if len(ma) != len(ref) or not np.array_equal(ma.SNP, ref.ID):
            raise ValueError('Imputed SNP universe/order differs from LD')
        same = (ma.A1.to_numpy()==ref.A1.to_numpy()) & (ma.A2.to_numpy()==ref.A2.to_numpy())
        flip = (ma.A1.to_numpy()==ref.A2.to_numpy()) & (ma.A2.to_numpy()==ref.A1.to_numpy())
        if not (same|flip).all():
            raise ValueError('Imputed allele mismatch')
        if not np.isfinite(ma[['freq','b','se','p','N']]).all().all():
            raise ValueError('Nonfinite imputed statistics')
        if not ((ma.freq>0)&(ma.freq<1)&(ma.se>0)&(ma.N>0)&ma.p.between(0,1)).all():
            raise ValueError('Invalid imputed statistic range')
        aligned = np.where(same, ma.b, -ma.b)
        freq = np.where(same, ma.freq, 1-ma.freq)
        counts['rows'] += len(ma)
        counts['af_difference_gt_0_2'] += int((np.abs(freq-ref.A1Freq.to_numpy())>.2).sum())
        for i in np.flatnonzero(ma.SNP.isin(['rs568860845','rs564119173']).to_numpy()):
            controls[ma.SNP.iloc[i]] = dict(ld_a1=ref.A1.iloc[i], beta=float(aligned[i]), frequency=float(freq[i]))
        mask = ref.Block.isin([370,618])
        part = ref.loc[mask, ['ID','Block','Index']].copy()
        part['b_aligned'] = aligned[mask]
        part['se_imp'] = ma.loc[mask,'se']
        pieces.append(part)
    if next(references, None) is not None or counts['rows'] != 13065104:
        raise ValueError('Incomplete imputed reference universe')
    for snp in ['rs568860845', 'rs564119173']:
        row = controls.get(snp)
        original = prep['strand_controls'][snp]
        beta, freq = float(original[4]), float(original[3])
        if row is not None and original[1] != row['ld_a1']:
            beta, freq = -beta, 1-freq
        if row is None or row['ld_a1'] != 'T' or not np.isclose(row['beta'],beta,rtol=2e-5) or not np.isclose(row['frequency'],freq,rtol=2e-5):
            raise ValueError(f'Corrected strand control did not survive imputation: {snp}: {row}')
    selected = pd.concat(pieces, ignore_index=True)
    checks = {}
    for block,sub in selected.groupby('Block'):
        sub = sub.sort_values('Index').reset_index(drop=True)
        checks[str(block)] = ld_screen(root,block,sub,pd.Series(False,index=sub.index))
    # Empirical fail-closed regression guard, not a formal calibration test.
    old_rms = {'370': .2854838175079698, '618': .40532662334974734}
    passed = all(np.isfinite(checks[b]['residual_rms_before']) for b in old_rms)
    if trait == 'MCH':
        passed &= all(checks[b]['residual_rms_before'] < old_rms[b] for b in old_rms)
    report = dict(passed=passed,counts=dict(counts),controls=controls,ld_checks=checks,
                  trait=trait, mch_regression_threshold_applied=trait == 'MCH',
                  gate='Input integrity and trait-specific source strand controls; regional RMS is diagnostic only outside MCH. Not proof of MCMC convergence.')
    (root/'qc/harmonized_imputation.json').write_text(json.dumps(clean(report),indent=2,allow_nan=False)+'\n')
    print(json.dumps(clean(report),indent=2,allow_nan=False),flush=True)
    if not passed:
        raise ValueError('Regional consistency did not improve; do not launch fits without review')
    (root/'status/harmonized_qc.complete').write_text('passed\n')


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--trait', default='MCH')
    args = parser.parse_args()
    main(args.root, args.trait)
