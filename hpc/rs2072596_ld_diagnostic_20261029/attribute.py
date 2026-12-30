#!/usr/bin/env python3
"""Configuration-only attribution controls; never update regional fits."""
import argparse
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

from diagnose import BINARY, SEARCH, SOURCE, TARGET, fixed_score, save


def main(root):
    data = np.load(root / 'results/aggregate_selected_LD.npz')
    ids = list(data['ids'])
    r = data['stored']
    z = pd.read_csv(SOURCE / 'finemap/input.z', sep=r'\s+').set_index('rsid', drop=False)
    s = pd.read_csv(SOURCE / 'summary.tsv', sep='\t').set_index('rsid', drop=False)
    qc = pd.read_csv(root / 'results/selected_reference_QC.tsv', sep='\t').set_index('rsid')
    out = root / 'attribution'
    out.mkdir()
    controls = []
    for rep in (1, 2, 3):
        run = f'k30_rep{rep}'
        members = pd.read_csv(SEARCH / 'runs' / run / 'output.config',
                              sep=r'\s+', nrows=1).iloc[0]['config'].split(',')
        kept = [rs for rs in members if qc.loc[rs, 'reference_mac_exact'] >= 20]
        ii = [ids.index(rs) for rs in kept]
        rr = r[np.ix_(ii, ii)]
        result = fixed_score(root, run+'_configuration_only_MAC20_control', kept, z, rr)
        result.update(original_run=run, retained_variants=len(kept),
                      removed_low_MAC_variants=[rs for rs in members if rs not in kept],
                      retained_target=TARGET in kept,
                      condition_number=float(np.linalg.cond(rr)),
                      minimum_eigenvalue=float(np.linalg.eigvalsh(rr)[0]))
        controls.append(result)
    # Check cached GWAS raw rows against the aligned summary, without changing
    # coding or taking unexplained statistical discordance as an allele flip.
    source_root = SOURCE.resolve().parents[1]
    raw = pd.read_csv(source_root / 'raw/chr19.tsv', sep='\t', dtype=str)
    positions = s.loc[[TARGET, 'rs80326512', 'rs62108401', 'rs62108403'], 'position'].astype(str)
    raw = raw[raw.GENPOS.isin(positions)].copy()
    raw.to_csv(out / 'focus_cached_raw_GWAS.tsv', sep='\t', index=False)
    raw_checks = []
    for rs in positions.index:
        row = s.loc[rs]
        match = raw[(raw.GENPOS == str(row.position)) &
                    (((raw.ALLELE1 == row.allele1) & (raw.ALLELE0 == row.allele2)) |
                     ((raw.ALLELE0 == row.allele1) & (raw.ALLELE1 == row.allele2)))]
        assert len(match) == 1
        v = match.iloc[0]
        same = v.ALLELE1 == row.allele1
        aligned_af = float(v.A1FREQ) if same else 1-float(v.A1FREQ)
        aligned_beta = float(v.BETA) if same else -float(v.BETA)
        assert abs(aligned_af-row.effect_allele_frequency) < 1e-7
        assert abs(aligned_beta-row.beta) < 1e-7
        raw_checks.append(dict(rsid=rs, original_cached_GWAS_AF=aligned_af,
                               native_reference_AF=float(qc.loc[rs, 'reference_a1_frequency_exact']),
                               AF_ratio=aligned_af/float(qc.loc[rs, 'reference_a1_frequency_exact']),
                               cached_raw_beta_AF_alignment_pass=True))
    log_audit = []
    for d in sorted((root / 'fixed_configuration_checks').iterdir()):
        p = d / 'output.log_config'
        if not p.exists() or d.name.startswith('toy_'):
            continue
        text = p.read_text()
        a = re.search(r'Log-Likelihood of configuration\s*:\s*([^\s]+)', text)
        b = re.search(r'Log10-BF of configuration\s*:\s*([^\s]+)', text)
        version_log = re.search(r'Welcome to FINEMAP v([^\s]+)', text)
        stdout = (d / 'stdout.txt').read_text()
        version_stdout = re.search(r'Welcome to FINEMAP v([^\s]+)', stdout)
        log_audit.append(dict(case=d.name,
                              log_likelihood_token=a.group(1) if a else None,
                              finite_log_likelihood=bool(a and np.isfinite(float(a.group(1)))),
                              log10_BF=float(b.group(1)) if b else None,
                              log_banner=version_log.group(1) if version_log else None,
                              stdout_banner=version_stdout.group(1) if version_stdout else None))
    all_metrics = pd.read_csv(root / 'results/configuration_diagnostics.tsv', sep='\t')
    grouped = []
    for cap, frame in all_metrics.groupby('k'):
        grouped.append(dict(k=int(cap), configurations=len(frame),
                            MAC_lt20_min=int(frame.reference_MAC_lt20.min()),
                            MAC_lt20_max=int(frame.reference_MAC_lt20.max()),
                            minimum_eigenvalue_min=float(frame.minimum_eigenvalue.min()),
                            maximum_condition_number=float(frame.condition_number.max()),
                            configurations_with_negative_augmented_R_z_eigenvalue=int(frame.augmented_R_z_min_eigenvalue.lt(-1e-8).sum())))
    save(out / 'summary.json', dict(
        configuration_only_MAC20_controls=controls, focus_raw_GWAS_checks=raw_checks,
        numerical_likelihood_audit=log_audit, configuration_groups=grouped,
        version_correction='The same executable prints v1.4.2 on stdout and v1.4.1 in log headers. '
                           'A preserved log header alone does not establish an old/new binary version change. '
                           'The frozen executable SHA256, not the inconsistent log banner, identifies these diagnostic runs.',
        interpretation_scope='Removing low-MAC members from a selected configuration is an attribution control, '
                             'not a region-wide rerun, a new candidate PIP, or a calibrated SNP exclusion rule.',
        original_results_modified=False))
    print(json.dumps(dict(controls=controls, focus=raw_checks, groups=grouped)), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    main(parser.parse_args().root)
