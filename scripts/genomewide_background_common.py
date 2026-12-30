"""Frozen paths and small utilities for coverage-only genome-wide backgrounds."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_motif_perturbation_pilot import Intervals, mutation, MAF_BINS

BASE = Path('/__vartfbridge__/work/varTFBridge')
ROOT = BASE / 'foodie_genomewide_background_20261021'
OLD = BASE / 'foodie_crosslocus_background_20261021'
PANEL = Path('/__vartfbridge__/work/finemap_gctb_foodie_ai_20261010/panel/traits')
CLUMP = Path('/__vartfbridge__/work/erythroid14_regenie_clump_finemap_hg38_20260919/traits')
GWFM = Path('/__vartfbridge__/work/erythroid14_regenie_gwfm_hg38_20260915/traits')
LD = '/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr{}_GEL'
FASTA = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')
PFMS = Path('/__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt')
TRAITS = ('MCH', 'MCV', 'RBCDW')
CELLS = ('K562', 'GM12878', 'HepG2')
KEYS = ['trait', 'method', 'cell', 'variant_key', 'selected_motif_id']
SEED_BP = 1000000


def read(path, **kwargs):
    return pd.read_csv(path, sep='\t', low_memory=False, **kwargs)


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for part in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(part)
    return digest.hexdigest()


def write_json(path, value):
    with Path(path).open('x') as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write('\n')


def start(path):
    checkpoint = path / 'COMPLETE.json'
    if checkpoint.exists():
        d = json.loads(checkpoint.read_text())
        for name, digest in d['outputs'].items():
            assert sha(path / name) == digest, name
        print('VERIFIED COMPLETED', path, flush=True)
        return False
    path.mkdir(parents=True, exist_ok=False)
    return True


def finish(path, **kwargs):
    write_json(path / 'COMPLETE.json', dict(**kwargs, outputs={p.name: sha(p) for p in path.iterdir() if p.is_file()}))


def tracks():
    receipt = json.loads((BASE / 'foodie_eregulon_calibration_20261021/base/dnase_receipt.json').read_text())
    for r in receipt['files']:
        assert sha(r['path']) == r['sha256']
    dnase = {c: Intervals([r['path'] for r in receipt['files'] if r['cell'] == c]) for c in CELLS}
    fp = {c: Intervals([BASE / 'foodie_three_cell_20261020/input' / f'{c}_NDR_Called_Footprints.bed']) for c in CELLS}
    return dnase, fp


def decode(block, n):
    codes = ((np.frombuffer(block, dtype=np.uint8)[:, None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3).ravel()[:n]
    return np.array([2., np.nan, 1., 0.], dtype=np.float32)[codes]


def reference(chrom):
    prefix = LD.format(chrom)
    n = 0
    with open(prefix + '.fam') as handle:
        for line in handle:
            assert line.split()[2:4] == ['0', '0']
            n += 1
    assert n == 24986
    return prefix, n, (n + 3) // 4


def unordered_key(chrom, pos, a, b):
    low, high = a.where(a <= b, b), b.where(a <= b, a)
    return chrom.astype(str).str.removeprefix('chr') + ':' + pos.astype(str) + ':' + low + ':' + high


def strata(maf, ref, alt):
    bins = np.clip(np.searchsorted(MAF_BINS, maf, side='right') - 1, 0, 6)
    return [str(b) + '|' + mutation(r, a) for b, r, a in zip(bins, ref, alt)]


def pip_state(raw, observed, ambiguous, qc):
    """Missing, invalid and QC-failed probabilities never become observed zero."""
    result = pd.Series('not_assessed_or_unmatched', index=raw.index)
    result.loc[observed] = 'invalid_pip'
    valid = observed & np.isfinite(raw) & raw.between(0, 1)
    result.loc[valid] = 'observed_qc_failed'
    result.loc[valid & qc] = 'observed_qc_passed'
    result.loc[ambiguous] = 'ambiguous_match'
    return result


def interval_blocks(seed_max_r2, threshold):
    """Close all intervening cuts for an LD edge, including transitive spans."""
    n = len(seed_max_r2)
    reach = np.arange(n)
    for i in range(n):
        hits = np.flatnonzero(seed_max_r2[i, i + 1:] >= threshold - 1e-6)
        if len(hits):
            reach[i] = i + 1 + hits[-1]
    labels = np.empty(n, dtype=int)
    end = -1
    current = -1
    for i in range(n):
        if i > end:
            current += 1
        end = max(end, int(reach[i]))
        labels[i] = current
    return labels
