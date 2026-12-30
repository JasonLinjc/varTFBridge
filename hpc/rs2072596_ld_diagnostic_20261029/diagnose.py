#!/usr/bin/env python3
"""Audit selected FINEMAP configurations without modifying scientific fits."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

import numpy as np
import pandas as pd

BASE = Path('/__vartfbridge__/work')
SOURCE = BASE / 'erythroid14_regenie_clump_finemap_hg38_20260919/traits/MCH/loci/MCHclump_chr19_9671411_16642797'
SEARCH = BASE / 'varTFBridge/rs2072596_mch_sensitivity_20261026'
REFERENCE = Path('/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr19_GEL')
BINARY = BASE / 'software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64'
TARGET = 'rs2072596'


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(16 * 1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def save(path, value):
    with path.open('x') as f:
        json.dump(value, f, indent=2, allow_nan=False)
        f.write('\n')


def decode(block, n):
    packed = np.frombuffer(block, dtype=np.uint8)
    codes = ((packed[:, None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3).ravel()[:n]
    return np.array([2., np.nan, 1., 0.])[codes]


def native_ld(ids, expected, out):
    """Genotypes remain in RAM; save aggregate QC and LD only."""
    wanted = set(ids)
    selected = {}
    with Path(str(REFERENCE) + '.bim').open() as f:
        for index, line in enumerate(f):
            fields = line.split()
            if fields[1] in wanted:
                assert fields[1] not in selected
                selected[fields[1]] = (index, fields)
    assert set(selected) == wanted
    with Path(str(REFERENCE) + '.fam').open() as f:
        n = sum(1 for _ in f)
    assert n == 24986
    width = (n + 3) // 4
    x = np.empty((len(ids), n))
    qc = []
    with Path(str(REFERENCE) + '.bed').open('rb') as f:
        assert f.read(3) == b'\x6c\x1b\x01'
        for i, rs in enumerate(ids):
            index, fields = selected[rs]
            row = expected.loc[rs]
            assert int(fields[3]) == int(row.position)
            assert fields[4:6] == [row.allele1, row.allele2]
            f.seek(3 + index * width)
            dosage = decode(f.read(width), n)
            missing = np.isnan(dosage)
            frequency = float(np.nanmean(dosage) / 2)
            allele_total = float(np.nansum(dosage))
            mac = min(allele_total, 2 * int((~missing).sum()) - allele_total)
            centered = dosage - 2 * frequency
            centered[missing] = 0
            norm = np.linalg.norm(centered)
            assert norm > 0
            x[i] = centered / norm
            qc.append(dict(rsid=rs, reference_a1_frequency_exact=frequency,
                           reference_mac_exact=mac, missing_rate=float(missing.mean()),
                           cached_a1_frequency=float(row.ld_a1_frequency),
                           gwas_a1_frequency=float(row.effect_allele_frequency),
                           allele_position_exact=True))
    r = x @ x.T
    np.clip(r, -1, 1, out=r)
    np.fill_diagonal(r, 1)
    del x
    pd.DataFrame(qc).to_csv(out / 'selected_reference_QC.tsv', sep='\t', index=False)
    return r, pd.DataFrame(qc).set_index('rsid')


def fixed_score(root, label, ids, z, r):
    """Score only the supplied configuration; resulting PIPs are not interpretable."""
    d = root / 'fixed_configuration_checks' / label
    d.mkdir(parents=True)
    z.loc[ids].to_csv(d / 'input.z', sep=' ', index=False)
    np.savetxt(d / 'input.ld', r, fmt='%.17g')
    paths = [d / x for x in ['input.z', 'input.ld', 'output.snp', 'output.config', 'output.cred', 'output.log']]
    (d / 'master').write_text('z;ld;snp;config;cred;log;n_samples\n' + ';'.join(map(str, paths)) + ';469407\n')
    cmd = [str(BINARY), '--config', '--in-files', str(d / 'master'),
           '--rsids', ','.join(ids), '--prior-std', '0.05', '--log']
    with (d / 'stdout.txt').open('x') as stdout, (d / 'stderr.txt').open('x') as stderr:
        proc = subprocess.run(cmd, stdout=stdout, stderr=stderr, cwd=d)
    result = dict(case=label, returncode=proc.returncode)
    result['stderr'] = (d / 'stderr.txt').read_text()[-1000:]
    path = d / 'output.config'
    if path.exists() and path.stat().st_size:
        f = pd.read_csv(path, sep=r'\s+', nrows=1)
        if len(f):
            row = f.iloc[0]
            result.update(log10bf=float(row.log10bf),
                          conditional_effect_sd_NA_count=sum(x == 'NA' for x in str(row['sd']).split(',')),
                          h2=float(row.h2) if 'h2' in row else None)
    log_path = d / 'output.log_config'
    if log_path.exists():
        log = log_path.read_text()
        match = re.search(r'Log10-BF of configuration\s*:\s*([^\s]+)', log)
        if match:
            value = float(match.group(1))
            result['log10bf'] = value if np.isfinite(value) else None
        match = re.search(r'Posterior SD of causal effects\s*:\s*([^\n]+)', log)
        if match:
            result['conditional_effect_sd_NA_count'] = sum(
                x.strip().lower() in {'na', 'nan', '-nan'} for x in match.group(1).split(',')
            )
        match = re.search(r'Regional SNP heritability\s*:\s*([^\s]+)', log)
        if match:
            value = float(match.group(1))
            result['h2'] = value if np.isfinite(value) else None
    result['scored'] = result.get('log10bf') is not None and not result['stderr']
    return result


def main(root):
    out = root / 'results'
    out.mkdir()
    z = pd.read_csv(SOURCE / 'finemap/input.z', sep=r'\s+').set_index('rsid', drop=False)
    s = pd.read_csv(SOURCE / 'summary.tsv', sep='\t').set_index('rsid', drop=False).loc[z.index]
    assert len(z) == 41746 and not z.index.duplicated().any()
    assert list(z.index) == (SOURCE / 'ld.snplist').read_text().splitlines()
    assert np.allclose(z.beta / z.se, s.z, atol=1e-7)
    frozen = json.loads((SEARCH / 'inputs/manifest.json').read_text())
    assert all(sha(SOURCE / name) == value for name, value in frozen['source_hashes'].items())
    stat_before = (SOURCE / 'ld.ld').stat()
    configs, wanted = {}, {TARGET, 'rs80326512'}
    for d in sorted((SEARCH / 'runs').iterdir()):
        f = pd.read_csv(d / 'output.config', sep=r'\s+', nrows=5)
        configs[d.name] = f
        for config in f['config']:
            wanted.update(config.split(','))
    wanted.update(s.z.abs().nlargest(100).index)
    wanted.update(s.loc[(s.position - 12885686).abs().le(250000)].z.abs().nlargest(100).index)
    # Reproducible diagnostic controls; not an experimental candidate background.
    rng = np.random.default_rng(20261029)
    for mask in [s.ld_minor_allele_count.lt(20), s.ld_minor_allele_count.ge(20) & s.maf.lt(.01), s.maf.ge(.01)]:
        pool = s.index[mask]
        wanted.update(rng.choice(pool, min(100, len(pool)), replace=False))
    ids = [rs for rs in z.index if rs in wanted]
    indices = np.array([z.index.get_loc(rs) for rs in ids])
    lookup = {int(index): i for i, index in enumerate(indices)}
    r = np.empty((len(ids), len(ids)))
    target_rows = {}
    print('EXTRACT_LD', len(ids), flush=True)
    rows = 0
    with (SOURCE / 'ld.ld').open('rb') as f:
        for index, line in enumerate(f):
            rows += 1
            if index not in lookup:
                continue
            row = np.fromstring(line.decode(), sep=' ')
            assert len(row) == len(z)
            r[lookup[index]] = row[indices]
            if z.index[index] in {TARGET, 'rs80326512'}:
                target_rows[z.index[index]] = row
    assert rows == len(z) and np.isfinite(r).all()
    np.savez_compressed(out / 'aggregate_selected_LD.npz', stored=r, ids=np.array(ids))
    print('RECOMPUTE_NATIVE_LD', flush=True)
    nr, qc = native_ld(ids, s, out)
    np.savez_compressed(out / 'aggregate_native_LD.npz', native=nr, ids=np.array(ids))
    aggregate = dict(selected_variants=len(ids), full_region_variants=len(z),
                     z_summary_order_exact=True, source_small_hashes_unchanged=True,
                     stored_symmetry_max_error=float(np.abs(r-r.T).max()),
                     stored_diagonal_max_error=float(np.abs(np.diag(r)-1).max()),
                     stored_native_max_difference=float(np.abs(r-nr).max()),
                     reference_vs_cached_AF_max_difference=float((qc.reference_a1_frequency_exact-qc.cached_a1_frequency).abs().max()))
    config_metrics, numerical = [], []
    for name, configs_frame in configs.items():
        for rank, row in configs_frame.iterrows():
            members = row['config'].split(',')
            ii = [ids.index(rs) for rs in members]
            rr = r[np.ix_(ii, ii)]
            nn = nr[np.ix_(ii, ii)]
            zz = s.loc[members, 'z'].to_numpy()
            e, v = np.linalg.eigh((rr+rr.T)/2)
            cc = qc.loc[members]
            # Necessary correlation-matrix compatibility in a same-sample model.
            # External LD, rare hard calls, covariates and varying N can violate it;
            # this is a diagnostic flag, not a significance test or allele-flip proof.
            ycorr = zz / np.sqrt(469407 - 2 + zz**2)
            augmented = np.block([[rr, ycorr[:, None]], [ycorr[None, :], np.ones((1, 1))]])
            ridge_results = []
            for eps in [1e-8, 1e-6, 1e-4, 1e-3]:
                regular = (1-eps)*rr + eps*np.eye(len(rr))
                inverse_z = np.linalg.solve(regular, zz)
                precision = np.linalg.inv(regular)
                residual = inverse_z / np.sqrt(np.diag(precision))
                ridge_results.append(dict(epsilon=eps, z_quadratic_over_N=float(zz @ inverse_z / 469407),
                                          maximum_abs_conditional_z=float(np.abs(residual).max())))
            metric = dict(run=name, rank=int(rank+1), k=len(members), original_log10bf=float(row.log10bf),
                          reference_MAC_lt20=int(cc.reference_mac_exact.lt(20).sum()),
                          abs_gwas_z_lt3=int(np.sum(np.abs(zz)<3)),
                          minimum_eigenvalue=float(e[0]), maximum_eigenvalue=float(e[-1]),
                          eigenvalues_lt_1e8=int(np.sum(e<1e-8)),
                          condition_number=float(np.linalg.cond(rr)),
                          maximum_off_diagonal_abs_r=float(np.max(np.abs(rr-np.eye(len(rr))))),
                          augmented_R_z_min_eigenvalue=float(np.linalg.eigvalsh(augmented)[0]),
                          Z_energy_in_small_eigenvalue_space=float(np.sum((v[:, e<1e-8].T @ zz)**2)),
                          native_stored_subset_max_difference=float(np.abs(rr-nn).max()),
                          conditional_effect_sd_NA_count=sum(x=='NA' for x in str(row['sd']).split(',')),
                          ridge_diagnostics=ridge_results)
            config_metrics.append(metric)
            if rank == 0:
                cases = [('stored', members, rr), ('native', members, nn),
                         ('stored_reversed', members[::-1], rr[::-1, ::-1]),
                         ('ridge_1e6', members, .999999*rr+1e-6*np.eye(len(rr))),
                         ('ridge_1e4', members, .9999*rr+1e-4*np.eye(len(rr)))]
                for label, selected, matrix in cases:
                    result = fixed_score(root, name+'_'+label, selected, z, matrix)
                    result.update(run=name, original_search_config_log10bf=float(row.log10bf))
                    numerical.append(result)
                print('CONFIG_DONE', name, json.dumps({k:v for k,v in metric.items() if k!='ridge_diagnostics'}), flush=True)
    # Pairwise signed-Z diagnostics across the complete region for target and proxy.
    # These are descriptive; multiple causal effects can also cause discordance.
    pair_rows = []
    for rs, correlations in target_rows.items():
        strong = (np.abs(correlations) >= .8) & (z.index != rs)
        for index in np.flatnonzero(strong):
            other = z.index[index]
            corr = float(correlations[index])
            denominator = np.sqrt(max(1-corr*corr, 1e-12))
            pair_rows.append(dict(anchor=rs, other=other, signed_r=corr,
                                  anchor_z=float(s.loc[rs, 'z']), other_z=float(s.loc[other, 'z']),
                                  signed_Z_residual=float((s.loc[other, 'z']-corr*s.loc[rs, 'z'])/denominator),
                                  reference_MAC=float(s.loc[other, 'ld_minor_allele_count'])))
    pd.DataFrame(pair_rows).to_csv(out / 'target_high_LD_signed_Z_checks.tsv', sep='\t', index=False)
    pd.DataFrame([{k:v for k,v in m.items() if k!='ridge_diagnostics'} for m in config_metrics]).to_csv(out/'configuration_diagnostics.tsv', sep='\t', index=False)
    pd.DataFrame(numerical).to_csv(out/'fixed_configuration_numerical_checks.tsv', sep='\t', index=False)
    save(out/'configuration_details.json', config_metrics)
    aggregate.update(
        preserved_original_sources=all(sha(SOURCE/name)==value for name,value in frozen['source_hashes'].items()),
        original_LD_stat_unchanged=(SOURCE/'ld.ld').stat().st_mtime_ns==stat_before.st_mtime_ns,
        diagnostic_only=True, all_fixed_configuration_checks_succeeded=all(x['returncode']==0 and x['scored'] for x in numerical),
        caveats=['Selected configurations and diagnostic controls are not a random full-region calibration.',
                 'Fixed-configuration PIPs are forced by selection and must not be used as scientific results.',
                 'Ridge matrices and reordered inputs are numerical diagnostics, not replacement LD or fine-mapping outputs.',
                 'Signed Z discrepancies do not by themselves establish allele flips or causality.'])
    save(out/'summary.json', aggregate)
    save(root/'COMPLETE.json', dict(configurations=len(config_metrics), fixed_configuration_checks=len(numerical)))
    print('COMPLETE', json.dumps(aggregate), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    args = parser.parse_args()
    main(args.root)
