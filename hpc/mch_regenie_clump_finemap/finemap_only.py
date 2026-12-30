#!/usr/bin/env python3
"""Run ordinary-region FINEMAP without changing frozen scientific settings."""
import argparse
import csv
import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys

PANEL = Path('/__vartfbridge__/work/erythroid14_regenie_clump_finemap_hg38_20260919')
TRAITS = 'HC HLDRC HLSRP HP IRF MCH MCHC MCV MRV MSCV RBC RBCDW RC RP'.split()
FINEMAP = '/__vartfbridge__/work/software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64'


def validate(loc):
    import numpy as np
    import pandas as pd
    data = pd.read_csv(loc / 'finemap/output.snp', sep=r'\s+')
    summary = pd.read_csv(loc / 'summary.tsv', sep='\t')
    if (data.rsid.duplicated().any() or set(data.rsid) != set(summary.rsid)
            or not np.isfinite(data.prob).all() or not data.prob.between(0, 1).all()):
        raise ValueError(f'Invalid FINEMAP variant coverage/PIPs: {loc}')
    return len(data), int((data.prob >= .9).sum())


def run(code, index):
    rows = list(csv.DictReader((code / 'tasks.tsv').open(), delimiter='\t'))
    row = rows[index]
    root = Path(row['root']) if row.get('root') else PANEL / 'traits' / row['trait']
    loc = root / 'loci' / row['locus_id']
    subprocess.run(['sha256sum', '--check', str(root / 'run_metadata/workflow.sha256')], check=True)
    with (loc / 'run.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (loc / 'finemap/success').exists():
            validate(loc)
            print('FINEMAP already complete; skipped', flush=True)
            return
        if any((loc / 'finemap').glob('output.*')):
            raise RuntimeError('Partial FINEMAP outputs preserved; explicit review required')
        if not (loc / 'ld_prepared.success').exists():
            if (loc / 'ld.ld').exists():
                raise RuntimeError('Partial LD preserved; explicit review required')
            (loc / 'finemap').mkdir(exist_ok=True)
            subprocess.run([sys.executable, str(root / 'workflow/ld_for_locus.py'),
                            '--root', str(root), '--locus', row['locus_id'],
                            '--chrom', row['chrom']], check=True)
        subprocess.run([FINEMAP, '--sss', '--in-files', str(loc / 'finemap/master'),
                        '--n-causal-snps', '10', '--n-threads', os.environ['SLURM_CPUS_PER_TASK'],
                        '--prob-cred-set', '0.95', '--log'], check=True)
        variants, high_pip = validate(loc)
        (loc / 'finemap/success').write_text('FINEMAP executed and PIP coverage validated; scientific QC required\n')
        (loc / 'finemap_only.complete').write_text(json.dumps(dict(
            job=os.environ['SLURM_JOB_ID'], variants=variants, pip_ge_09=high_pip,
            susie_not_requested=True)) + '\n')
        # Never mark two-method execution.complete for FINEMAP-only execution.


def collect(code):
    records = []
    for trait in TRAITS:
        root = PANEL / 'traits' / trait
        for row in csv.DictReader((root / 'manifests/all_loci.tsv').open(), delimiter='\t'):
            if not 2 <= int(row['n_variants_raw']) <= 50000:
                continue
            loc = root / 'loci' / row['locus_id']
            rec = dict(trait=trait, locus_id=row['locus_id'], finemap='missing',
                       susie_success=(loc / 'susie/success').exists(), variants='', pip_ge_09='')
            if (loc / 'finemap/success').exists():
                try:
                    rec['variants'], rec['pip_ge_09'] = validate(loc)
                    rec['finemap'] = 'validated_execution'
                except Exception as exc:
                    rec['finemap'] = 'invalid: ' + str(exc)
            records.append(rec)
    with (code / 'finemap_status.tsv').open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)
    complete = sum(r['finemap'] == 'validated_execution' for r in records)
    (code / 'summary.json').write_text(json.dumps(dict(
        ordinary_regions=len(records), finemap_complete=complete,
        scientific_qc='pending; execution/PIP integrity is not convergence or robustness validation',
        oversized_regions='excluded; workflow unchanged'), indent=2) + '\n')
    if complete != len(records):
        raise SystemExit('Incomplete or invalid FINEMAP results; see finemap_status.tsv')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['run', 'collect'])
    parser.add_argument('--code', type=Path, required=True)
    args = parser.parse_args()
    if args.mode == 'run':
        run(args.code, int(os.environ['SLURM_ARRAY_TASK_ID']))
    else:
        collect(args.code)
