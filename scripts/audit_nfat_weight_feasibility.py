#!/usr/bin/env python3
"""Post-run covariate-only feasibility diagnostic, not a replacement fit."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linprog

ROOT = Path('/__vartfbridge__/work/varTFBridge/foodie_nfat_continuous_matching_20261021/results')


def main():
    members = pd.read_csv(ROOT / 'target_weighted_membership.tsv.gz', sep='\t')
    source = pd.read_csv(ROOT / 'expanded_accessible_source.tsv.gz', sep='\t')
    target = source.loc[source.control_variant_key.eq('21:34908600:T>C')].iloc[0]
    rows = []
    for label, f in members.groupby('comparison'):
        x = (f[['maf', 'gc_fraction', 'binding']].to_numpy()
             - target[['maf', 'gc_fraction', 'binding']].to_numpy(float)) / [.05, .1, .1]
        groups = pd.get_dummies(f.unit_id).to_numpy(float).T
        chroms = pd.get_dummies(f.chrom).to_numpy(float).T
        # Sufficient, deliberately strict dispersion constraints:
        # group mass <=1/20 and chromosome mass <=1/10 imply the corresponding
        # Kish dispersion lower bounds; they are not independent sample sizes.
        upper = np.vstack([abs(x).T, groups, chroms])
        bounds = np.r_[.35, .5, .5, np.full(len(groups), .05), np.full(len(chroms), .1)]
        equal = np.vstack([np.ones(len(f)), x.T])
        for dispersion in [50, 100]:
            fit = linprog(np.zeros(len(f)), A_ub=upper, b_ub=bounds,
                          A_eq=equal, b_eq=[1., 0., 0., 0.],
                          bounds=[(0, 1 / dispersion)] * len(f), method='highs')
            result = dict(comparison=label, snp_mass_cap=1 / dispersion,
                          available_n=len(f), feasible=bool(fit.success),
                          solver_status=int(fit.status), message=str(fit.message))
            if fit.success:
                w = fit.x
                assert np.max(abs(equal @ w - [1, 0, 0, 0])) < 1e-7
                assert np.max(upper @ w - bounds) < 1e-7
                result.update(positive_weights=int((w > 1e-10).sum()),
                              snp_weight_dispersion_n=float(1 / (w @ w)),
                              max_group_mass=float((groups @ w).max()),
                              max_chromosome_mass=float((chroms @ w).max()))
            rows.append(result)
    print(json.dumps(dict(post_run_diagnostic=True, outcomes_used=False,
                          weights_saved_or_applied=False, heldout_validation_run=False,
                          not_a_replacement_for_preregistered_v1=True, results=rows), indent=2))


if __name__ == '__main__':
    main()
