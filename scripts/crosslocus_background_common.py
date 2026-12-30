"""Chromosome-blocked descriptive backgrounds, not inferential P values."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from eregulon_calibration_common import (
    RUN as PARENT, PREVIOUS, SOURCE, PFMS, FASTA, CELLS, TRAITS, read, sha,
)

ROOT = PARENT.parent / 'foodie_crosslocus_background_20261021'
V2 = PARENT.parent / 'foodie_background_exhaustive_20261021'
PANEL = Path('/__vartfbridge__/work/finemap_gctb_foodie_ai_20261010/panel/traits')
KEYS = ['trait', 'method', 'cell', 'variant_key', 'selected_motif_id']
N_BOOT = 1999


def save_json(path, obj):
    with Path(path).open('x') as handle:
        json.dump(obj, handle, indent=2)
        handle.write('\n')


def signature(source, extra=()):
    paths = [Path(source), Path(__file__), Path(__file__).with_name('eregulon_calibration_common.py'),
             Path(__file__).with_name('run_motif_perturbation_pilot.py'), ROOT / 'analysis_plan.md', *extra]
    return {str(p): sha(p) for p in paths}


def rng_for(key):
    seed = int(hashlib.sha256(('foodie-crosslocus-v3:' + key).encode()).hexdigest()[:16], 16)
    return np.random.default_rng(seed)


def blocked_summary(observed, values, units, chromosomes, seed, bootstrap=True):
    """Equal units within chromosomes; whole chromosomes are resampling clusters."""
    values = np.asarray(values, dtype=float)
    units = np.asarray(units, dtype=str)
    chromosomes = np.asarray(chromosomes, dtype=str)
    assert len(values) == len(units) == len(chromosomes)
    assert np.isfinite(values).all() and (values >= 0).all()
    empty = dict(n_controls=0, n_units=0, n_chromosomes=0, coverage='no_controls',
        pooled_tail_rank=np.nan, balanced_tail_fraction=np.nan, smoothed_chrom_tail=np.nan,
        balanced_background_mean=np.nan, observed_excess=np.nan, tail_zero=False,
        bootstrap_tail_low=np.nan, bootstrap_tail_high=np.nan, bootstrap_mean_low=np.nan,
        bootstrap_mean_high=np.nan, leave_chrom_tail_max=np.nan, leave_chrom_excess_min=np.nan,
        max_unit_count_share=np.nan, max_chrom_count_share=np.nan,
        biological_exchangeability_validated=False)
    if not len(values):
        return empty, pd.DataFrame(columns=['unit_id', 'chrom', 'n', 'tail_fraction', 'mean_abs_ms']), pd.DataFrame(columns=['chrom', 'n', 'units', 'tail_fraction', 'mean_abs_ms'])
    d = pd.DataFrame({'unit_id': units, 'chrom': chromosomes, 'abs_ms': values,
                      'exceed': values >= observed - 1e-12})
    assert d.groupby('unit_id').chrom.nunique().eq(1).all()
    u = d.groupby(['unit_id', 'chrom'], sort=True).agg(n=('abs_ms', 'size'),
        tail_fraction=('exceed', 'mean'), mean_abs_ms=('abs_ms', 'mean')).reset_index()
    c = u.groupby('chrom', sort=True).agg(n=('n', 'sum'), units=('unit_id', 'size'),
        tail_fraction=('tail_fraction', 'mean'), mean_abs_ms=('mean_abs_ms', 'mean')).reset_index()
    nc = len(c)
    tails = c.tail_fraction.to_numpy()
    means = c.mean_abs_ms.to_numpy()
    result = dict(empty, n_controls=len(d), n_units=len(u), n_chromosomes=nc,
        coverage='adequate_count_and_clusters' if len(d) >= 100 and len(u) >= 20 and nc >= 10 else 'limited_count_or_clusters',
        pooled_tail_rank=float((1 + d.exceed.sum()) / (len(d) + 1)),
        balanced_tail_fraction=float(tails.mean()), smoothed_chrom_tail=float((1 + tails.sum()) / (nc + 1)),
        balanced_background_mean=float(means.mean()), observed_excess=float(observed - means.mean()),
        tail_zero=bool(tails.sum() == 0), max_unit_count_share=float(u.n.max() / len(d)),
        max_chrom_count_share=float(c.n.max() / len(d)))
    if nc >= 2:
        result['leave_chrom_tail_max'] = float(((tails.sum() - tails) / (nc - 1)).max())
        result['leave_chrom_excess_min'] = float((observed - (means.sum() - means) / (nc - 1)).min())
    if bootstrap and nc >= 5:
        draws = rng_for(seed).integers(0, nc, size=(N_BOOT, nc))
        a = np.quantile(tails[draws].mean(axis=1), [.025, .975])
        b = np.quantile(means[draws].mean(axis=1), [.025, .975])
        result.update(bootstrap_tail_low=float(a[0]), bootstrap_tail_high=float(a[1]),
                      bootstrap_mean_low=float(b[0]), bootstrap_mean_high=float(b[1]))
    return result, u, c


def primary_gate(row):
    return (row['coverage'] == 'adequate_count_and_clusters'
        and row['balanced_tail_fraction'] <= .05 and row['bootstrap_tail_high'] <= .10
        and row['leave_chrom_tail_max'] <= .10 and row['leave_chrom_excess_min'] > 0)


def sensitivity_gate(row):
    return row['n_controls'] >= 20 and row['n_units'] >= 5 and row['n_chromosomes'] >= 5 and row['balanced_tail_fraction'] <= .10
