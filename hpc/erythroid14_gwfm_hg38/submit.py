#!/usr/bin/env python3
"""Submit a bounded, per-trait-dependent hg38-only panel. Never cancel old jobs."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

SLURM = Path('/__vartfbridge__/slurm')
PILOT = Path('/__vartfbridge__/work/mch_regenie_strand_harmonized_20260912')
EXPECTED = {'HC', 'HP', 'MCHC', 'MCV', 'RBC', 'RBCDW', 'HLDRC', 'HLSRP', 'IRF', 'MRV', 'MSCV', 'RC', 'RP'}


def read_manifest(path):
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    if len(rows) != 13 or {r['trait'] for r in rows} != EXPECTED:
        raise ValueError('Expected exactly 13 new erythroid traits; MCH is reused')
    for row in rows:
        if row['source'] != f"{row['trait']}.site_all_site_all_var_result.2025-08-06.txt":
            raise ValueError('Unexpected source filename')
        if len(row['sha256']) != 64 or any(c not in '0123456789abcdef' for c in row['sha256']):
            raise ValueError('Missing source hash')
        if int(row['bytes']) < 1000000000:
            raise ValueError('Expected full, unfiltered source table')
    return rows


def submit(panel):
    rows = read_manifest(panel / 'workflow/traits.tsv')
    metadata = panel / 'run_metadata/submission.json'
    if metadata.exists():
        raise FileExistsError('Existing submission: inspect recorded IDs; do not duplicate')
    if not (PILOT / 'status/hg38.complete').is_file() or not (PILOT / 'results/MCH_hg38.forward.snpRes.gz').is_file():
        raise ValueError('Completed corrected MCH pilot missing')
    if not (panel / 'source').is_dir():
        raise FileNotFoundError('Source staging directory missing')
    for name in ['run_metadata', 'log', 'traits']:
        (panel / name).mkdir(exist_ok=True)
    (panel / 'traits/MCH').symlink_to(PILOT)
    chain = panel / 'source/hg19ToHg38.over.chain.gz'
    if not chain.exists():
        chain.symlink_to(PILOT / 'source/hg19ToHg38.over.chain.gz')
    for row in rows:
        root = panel / 'traits' / row['trait']
        root.mkdir(exist_ok=False)
        for name in ['qc', 'input_ma', 'imputed', 'status', 'results', 'log']:
            (root / name).mkdir()
    hashes = [hashlib.sha256(p.read_bytes()).hexdigest() + '  ' + str(p)
              for p in sorted((panel / 'workflow').iterdir()) if p.is_file()]
    (panel / 'run_metadata/workflow.sha256').write_text('\n'.join(hashes) + '\n')
    state = dict(panel=str(panel), reused_mch=str(PILOT), traits=rows, jobs={},
                 state='SUBMITTING_HELD', fit_threads=64, imputation_threads=8,
                 max_concurrent_fits=4, max_concurrent_imputations=4,
                 genome_build='hg38', numerical_ld='UKB10K13M: same eigen matrices as corrected MCH pilot',
                 scientific_status='Outputs require per-trait convergence review')
    state['source_gate'] = 'Each preparation waits at most 2h for exact byte count, then verifies local-source SHA256 before processing'

    def save():
        metadata.write_text(json.dumps(state, indent=2) + '\n')

    def job(stage, resources, dependency=None):
        args = [str(SLURM / 'sbatch'), '--parsable', f'--chdir={panel}',
                f'--job-name=ery14_{stage}', f'--output={panel}/log/{stage}.%A_%a.out',
                f'--error={panel}/log/{stage}.%A_%a.err', '--array=1-13%4', *resources]
        if dependency:
            args.append(f'--dependency=aftercorr:{dependency}')
        else:
            args.append('--hold')
        args += [str(panel / 'workflow/stage.sh'), str(panel), stage]
        result = subprocess.check_output(args, text=True).strip()
        state['jobs'][stage] = result
        save()
        if not result.isdigit():
            raise RuntimeError(f'Ambiguous submission; inspect saved response: {result}')
        return result

    save()
    prep = job('prepare', ['--partition=cpu1,cpu2', '--cpus-per-task=4', '--mem=96G', '--time=06:00:00'])
    imp = job('impute', ['--partition=fat,sugon', '--cpus-per-task=8', '--mem=800G', '--time=2-00:00:00'], prep)
    qc = job('qc', ['--partition=cpu1,cpu2', '--cpus-per-task=2', '--mem=16G', '--time=04:00:00'], imp)
    fit = job('fit', ['--partition=sugon', '--exclusive', '--nodes=1', '--ntasks=1',
                     '--cpus-per-task=64', '--mem=800G', '--time=7-00:00:00'], qc)
    job('export', ['--partition=cpu1,cpu2', '--cpus-per-task=2', '--mem=24G', '--time=06:00:00'], fit)
    state['state'] = 'SUBMITTED_HELD'
    save()
    subprocess.check_call([str(SLURM / 'scontrol'), 'release', prep])
    state['state'] = 'RELEASED'
    save()
    print(json.dumps(state, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--panel', type=Path, required=True)
    args = parser.parse_args()
    submit(args.panel.resolve())
