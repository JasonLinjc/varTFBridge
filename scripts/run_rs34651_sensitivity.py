"""Reuse frozen-input FINEMAP sensitivity for rs34651 without QC overrides."""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd


def main(args):
    spec = importlib.util.spec_from_file_location('core', args.core)
    core = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(core)
    core.SOURCE = args.source
    core.TARGET = 'rs34651'
    if args.stage == 'prepare':
        z = pd.read_csv(args.source/'finemap/input.z', sep=r'\s+')
        s = pd.read_csv(args.source/'summary.tsv', sep='\t')
        assert list(z.rsid) == list(s.rsid) == (args.source/'ld.snplist').read_text().splitlines()
        assert (z[['allele1','allele2','position']].to_numpy() == s[['allele1','allele2','position']].to_numpy()).all()
        assert np.allclose(z.beta, s.z * s.se, rtol=1e-9, atol=1e-12)
        assert np.allclose(z.se, s.se) and np.allclose(z.maf, s.maf)
        target = int(np.flatnonzero(z.rsid.eq('rs34651'))[0])
        rng = np.random.default_rng(20261105)
        chosen = sorted(set(rng.choice(len(z), min(300,len(z)), replace=False)) | {target})
        lookup = {index:j for j,index in enumerate(chosen)}
        sub = np.empty((len(chosen),len(chosen)))
        target_row = None
        target_col = np.empty(len(z))
        max_diag = 0
        max_abs = 0
        with (args.source/'ld.ld').open() as handle:
            for i,line in enumerate(handle):
                row = np.fromstring(line, sep=' ')
                assert len(row) == len(z) and np.isfinite(row).all()
                max_diag = max(max_diag, abs(row[i]-1))
                max_abs = max(max_abs, float(abs(row).max()))
                target_col[i] = row[target]
                if i == target:
                    target_row = row.copy()
                if i in lookup:
                    sub[lookup[i]] = row[chosen]
        assert i+1 == len(z) and max_diag < 1e-8 and max_abs <= 1+1e-8
        symmetry = float(abs(sub-sub.T).max())
        target_symmetry = float(abs(target_row-target_col).max())
        assert symmetry < 1e-8 and target_symmetry < 1e-8
        selected = s.loc[(abs(target_row) >= .8) & ~s.rsid.eq('rs34651')].copy()
        selected['r_to_rs34651'] = target_row[selected.index]
        selected['pair_z_residual_descriptive'] = (selected.z-selected.r_to_rs34651*s.iloc[target].z)/np.sqrt(np.maximum(1-selected.r_to_rs34651**2,1e-12))
        args.root.mkdir(parents=True, exist_ok=True)
        selected.to_csv(args.root/'target_LD_neighbours.tsv',sep='\t',index=False)
        report = dict(variants=len(z), target=s.iloc[target].to_dict(),
                      order_alleles_beta_se_maf_verified=True, full_LD_finite=True,
                      max_diagonal_error=max_diag, max_absolute_r=max_abs,
                      sampled_symmetry_error=symmetry, target_row_symmetry_error=target_symmetry,
                      minimum_sampled_eigenvalue=float(np.linalg.eigvalsh(sub)[0]),
                      sampled_variants=len(chosen), high_LD_neighbours=len(selected),
                      scope='Representation and numeric screen, not a full native-genotype or GWAS-mismatch clearance; no filtering or regularisation.')
        (args.root/'representation_audit.json').write_text(json.dumps(report,indent=2)+'\n')
        core.prepare(args.root)
    elif args.stage == 'run':
        core.run(args.root,args.index)
    else:
        core.collect(args.root)


if __name__ == '__main__':
    p = argparse.ArgumentParser(__doc__)
    p.add_argument('stage', choices=['prepare','run','collect'])
    for key in ['core','source','root']:
        p.add_argument('--'+key,type=Path,required=True)
    p.add_argument('--index',type=int)
    main(p.parse_args())
