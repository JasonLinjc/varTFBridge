#!/usr/bin/env python3
"""Retrieve on the HPC gateway, then dispatch compute-only coloc jobs."""
import argparse
import fcntl
import json
import subprocess
from pathlib import Path


def main(root):
    lock = (root/'metadata/fetch_controller.lock').open('w')
    fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
    subprocess.run(['/__vartfbridge__/shared/software/Miniconda3/bin/python',
                    str(root/'workflow/prepare.py'),'fetch','--root',str(root)],check=True)
    jobs_path = root/'metadata/jobs.json'
    jobs = json.loads(jobs_path.read_text())
    for stage,resources,dependency in [
        ('analyze',['--cpus-per-task=2','--mem=16G','--time=04:00:00','--array=0-13%4'],jobs['extract']),
        ('collect',['--cpus-per-task=1','--mem=4G','--time=00:30:00'],None)]:
        if stage in jobs:
            continue
        dep = dependency or jobs['analyze']
        cmd=['/__vartfbridge__/slurm/sbatch','--parsable','--partition=cpu1,cpu2,sugon',
             f'--chdir={root}',f'--job-name=regenie_coloc_{stage}',f'--dependency=afterok:{dep}',
             f'--output={root}/logs/{stage}.%A_%a.out',f'--error={root}/logs/{stage}.%A_%a.err',
             *resources,str(root/'workflow/stage.sh'),str(root),stage]
        jobs[stage]=subprocess.check_output(cmd,text=True).strip().split(';')[0]
        jobs_path.write_text(json.dumps(jobs,indent=2)+'\n')
        print(stage,jobs[stage],flush=True)
    (root/'metadata/fetch_and_dispatch.success').write_text('All inputs fetched and downstream jobs submitted.\n')


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    main(p.parse_args().root)
