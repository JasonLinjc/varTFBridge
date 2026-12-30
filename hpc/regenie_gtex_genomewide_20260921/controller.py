#!/usr/bin/env python3
"""Idempotent HPC dispatch after verified inputs; no recurring notifications."""
import argparse
import fcntl
import json
import subprocess
import time
from pathlib import Path

import pandas as pd
import pysam

from common import PYTHON, SLURM, TRAITS, TISSUES, save_json, sha256


def submit(root, stage, args, dependencies=None):
    path = root/'metadata/jobs.json'
    jobs = json.loads(path.read_text())
    if stage in jobs:
        return jobs[stage]
    command = [SLURM+'/sbatch','--parsable','--partition=cpu1,cpu2,sugon',f'--chdir={root}',
        f'--job-name=coloc_all_{stage}',f'--output={root}/logs/{stage}.%A_%a.out',f'--error={root}/logs/{stage}.%A_%a.err']
    # Finished jobs can age out of Slurm's dependency cache. Accounting still
    # verifies their successful completion; only unfinished jobs need afterok.
    pending_dependencies = [job for job in (dependencies or []) if not state(job)]
    if pending_dependencies:
        command.append('--dependency=afterok:'+':'.join(pending_dependencies))
    command += args+[str(root/'workflow/stage.sh'),str(root),stage]
    jobs[stage] = subprocess.check_output(command,text=True).strip().split(';')[0]
    save_json(path,jobs)
    print('Submitted',stage,jobs[stage],flush=True)
    return jobs[stage]


def state(job):
    output = subprocess.check_output([SLURM+'/sacct','-j',job,'-X','-n','-P','--format=State'],text=True)
    states = [line.split('|')[0].split()[0] for line in output.splitlines() if line.strip()]
    failed = {'FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','BOOT_FAIL','DEADLINE'}
    if any(s in failed for s in states):
        raise RuntimeError(f'Upstream job {job} failed: {states}')
    return bool(states) and all(s=='COMPLETED' for s in states)


def main(root):
    lock = (root/'metadata/controller.lock').open('w')
    fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
    jobs = json.loads((root/'metadata/jobs.json').read_text())
    while not (root/'validation/success').exists():
        state(jobs['validation'])
        time.sleep(30)
    gwas_job = submit(root,'gwas',['--cpus-per-task=2','--mem=24G','--time=12:00:00','--array=0-13%3'])
    # Resume a failed/disconnected transfer only when the download lock is free.
    attempts = 0
    while not (root/'downloads/success').exists():
        download_lock = (root/'downloads/download.lock').open('a')
        try:
            fcntl.flock(download_lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            download_lock.close()
            state(gwas_job)
            time.sleep(30)
            continue
        fcntl.flock(download_lock,fcntl.LOCK_UN)
        download_lock.close()
        attempts += 1
        if attempts>3:
            raise RuntimeError('GTEx download did not complete after three resumptions')
        result = subprocess.run([PYTHON,str(root/'workflow/download.py'),'--root',str(root)])
        if result.returncode:
            time.sleep(30)
    eqtl_tasks = []
    for tissue in TISSUES:
        path = root/'downloads'/f'{tissue}.tsv.gz'
        with pysam.TabixFile(str(path)) as source:
            for chrom in source.contigs:
                eqtl_tasks.append(dict(task_id=len(eqtl_tasks),tissue=tissue,chrom=chrom))
    pd.DataFrame(eqtl_tasks).to_csv(root/'metadata/eqtl_tasks.tsv',sep='\t',index=False)
    eqtl_job = submit(root,'eqtl',['--cpus-per-task=4','--mem=48G','--time=12:00:00',f'--array=0-{len(eqtl_tasks)-1}%4'])
    while not all((root/'gwas'/trait/'success').exists() for trait in TRAITS):
        state(gwas_job)
        state(eqtl_job)
        time.sleep(30)
    tasks = []
    for trait in TRAITS:
        qc = json.loads((root/'gwas'/trait/'qc.json').read_text())
        for chrom,count in qc['chromosome_rows'].items():
            if count:
                tasks.append(dict(task_id=len(tasks),trait=trait,chrom=chrom))
    pd.DataFrame(tasks).to_csv(root/'metadata/tasks.tsv',sep='\t',index=False)
    save_json(root/'metadata/workflow_sha256.json',{p.name:sha256(p) for p in (root/'workflow').iterdir() if p.is_file()})
    priority = submit(root,'priority',['--cpus-per-task=2','--mem=12G','--time=12:00:00',f'--array=0-{len(tasks)-1}%16'],[gwas_job,eqtl_job])
    submit(root,'collect_priority',['--cpus-per-task=2','--mem=32G','--time=04:00:00'],[priority])
    background = submit(root,'background',['--cpus-per-task=2','--mem=12G','--time=12:00:00',f'--array=0-{len(tasks)-1}%16'],[priority])
    submit(root,'collect_all',['--cpus-per-task=2','--mem=32G','--time=12:00:00'],[background])
    save_json(root/'metadata/dispatch_complete.json',dict(status='all_stages_submitted',tasks=len(tasks),eqtl_tasks=len(eqtl_tasks)))
    failure = root/'metadata/controller_failure.json'
    if failure.exists():
        failure.rename(root/'metadata'/f'controller_failure.recovered.{time.time_ns()}.json')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    args = parser.parse_args()
    try:
        main(args.root)
    except Exception as error:
        save_json(args.root/'metadata/controller_failure.json',dict(error=repr(error)))
        raise
