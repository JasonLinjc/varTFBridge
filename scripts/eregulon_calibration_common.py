"""Shared descriptive calibration utilities; no causal probability model."""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

CELLS = ('K562', 'GM12878', 'HepG2')
TRAITS = ('MCH', 'MCV', 'RBCDW')
METHODS = ('FINEMAP', 'GCTB')
BASE = Path('/__vartfbridge__/work/varTFBridge')
RUN = BASE / 'foodie_eregulon_calibration_20261021'
OLD = BASE / 'foodie_bulk_network_v1_20261021/results'
PREVIOUS = BASE / 'foodie_motif_ld_calibration_20261021'
SOURCE = BASE / 'foodie_three_cell_20261020'
PFMS = Path('/__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt')
FASTA = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')


def read(path, **kwargs):
    return pd.read_csv(path, sep='\t', keep_default_na=False, low_memory=False, **kwargs)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def bh(values):
    values = np.asarray(values, dtype=float)
    assert np.isfinite(values).all() and ((values >= 0) & (values <= 1)).all()
    if not len(values):
        return values.copy()
    order = np.argsort(values, kind='stable')
    q = np.minimum.accumulate((values[order] * len(values) / np.arange(1, len(values)+1))[::-1])[::-1]
    result = np.empty(len(values))
    result[order] = np.minimum(q, 1)
    return result


def merge_intervals(rows):
    out = []
    for a, b in sorted(set(map(tuple, rows))):
        assert a < b
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return np.asarray(out, dtype=np.int64).reshape(-1, 2)


def tail_summary(observed, controls):
    controls = np.asarray(controls, dtype=float)
    n = len(controls)
    mean = float(controls.mean()) if n else np.nan
    exceed = int((controls >= observed - 1e-12).sum())
    status = 'insufficient' if n < 20 else 'limited' if n < 100 else 'adequate_count_only'
    relative = np.nan
    stability = 'not_assessed_n_lt64'
    if n >= 64:
        if mean > 0:
            relative = abs(float(controls[:32].mean()) - mean) / mean
            stability = 'unstable' if relative > .2 else 'nested_means_within20pct'
        else:
            stability = 'zero_expectation'
    return dict(n_controls=n, background_mean=mean, observed_minus_background=observed-mean,
                empirical_tail_rank=(1+exceed)/(n+1) if n else np.nan,
                tail_exceedances=exceed, tail_resolution=1/(n+1) if n else np.nan,
                background_status=status, nested_relative_change=relative,
                background_stability=stability, exchangeability_validated=False)
