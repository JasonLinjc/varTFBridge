#!/usr/bin/env python3
"""Reuse the tested signed genotype-Gram implementation without its 1% cutoff."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd

from make_ld import make_ld
from prepare_mch import LD_PATTERN


def main(root, locus, chrom):
    loc = root / 'loci' / locus
    if (loc / 'ld.ld').exists():
        raise FileExistsError('Existing LD output; review rather than overwrite')
    make_ld(Path(LD_PATTERN.format(chrom=chrom)), loc / 'variants.extract', loc / 'ld', maf=0., geno=.02)
    subprocess.check_call([sys.executable, str(root / 'workflow/order_locus_inputs.py'),
         '--raw-summary', str(loc / 'summary.raw.tsv'), '--snplist', str(loc / 'ld.snplist'),
         '--ld', str(loc / 'ld.ld'), '--output-dir', str(loc), '--min-variants', '2', '--max-variants', '50000'])
    summary = pd.read_csv(loc / 'summary.tsv', sep='\t')
    actual = pd.read_csv(loc / 'ld.variant_qc.tsv', sep='\t')
    if not summary.rsid.equals(actual.rsid):
        raise ValueError('LD/summary order mismatch')
    if not np.allclose(summary.ld_a1_frequency, actual.ld_a1_frequency, atol=1e-4, rtol=0):
        raise ValueError('Cached frequency differs from actual genotype A1 dosage')
    mismatch = np.abs(summary.effect_allele_frequency-actual.ld_a1_frequency)
    if (mismatch > .1001).any():
        raise ValueError('Actual LD allele frequency incompatible with summary effects')
    report = dict(variants=len(summary), median_n=float(summary.n.median()),
                  n_min=float(summary.n.min()), n_max=float(summary.n.max()),
                  n_spread_ratio=float(summary.n.max()/summary.n.min()),
                  low_ld_mac_lt_20=int((summary.ld_minor_allele_count<20).sum()),
                  gwas_maf_lt_0_01=int((summary.maf<.01).sum()),
                  max_frequency_difference=float(mismatch.max()),
                  allele_order='Native hg38 BIM A1 dosage; beta and z aligned to A1',
                  ld_reference_n=24986, additional_ld_maf_filter=0., missingness_max=.02)
    (loc / 'ld_summary_qc.json').write_text(json.dumps(report, indent=2)+'\n')
    (loc / 'ld_prepared.success').write_text('passed\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--locus', required=True)
    parser.add_argument('--chrom', type=int, required=True)
    args = parser.parse_args()
    main(args.root, args.locus, args.chrom)
