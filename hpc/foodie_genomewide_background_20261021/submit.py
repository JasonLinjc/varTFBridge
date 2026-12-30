#!/usr/bin/env python3
"""Submit the frozen dependency graph once, after chr22 worker smoke passes."""
import hashlib
import json
from pathlib import Path
import subprocess

ROOT = Path('/__vartfbridge__/work/varTFBridge/foodie_genomewide_background_20261021')
SBATCH = '/__vartfbridge__/slurm/sbatch'


def main():
    receipt = ROOT / 'submission.json'
    if receipt.exists():
        print(receipt.read_text())
        return
    for folder in ['prepared/chr22', 'ld/chr22']:
        complete = json.loads((ROOT / folder / 'COMPLETE.json').read_text())
        for name, digest in complete['outputs'].items():
            assert hashlib.sha256((ROOT / folder / name).read_bytes()).hexdigest() == digest
    names = ['annotate_genomewide_background.py', 'score_genomewide_background.py', 'collect_genomewide_background.py']
    with (ROOT / 'downstream.sha256').open('x') as handle:
        for name in names:
            path = ROOT / 'code' / name
            compile(path.read_text(), str(path), 'exec')
            handle.write(hashlib.sha256(path.read_bytes()).hexdigest() + '  ' + str(path) + '\n')
    state = dict(status='submitting', root=str(ROOT), jobs={},
        endpoint='coverage_only', old_results_preserved=True, missing_pip_imputed=False)
    with receipt.open('x') as handle:
        json.dump(state, handle, indent=2)

    def submit(stage, cpus, memory, array=None, dependencies=()):
        command = [SBATCH, '--parsable', '--job-name=foodie_gw_' + stage, '--partition=cpu2',
            '--cpus-per-task=' + str(cpus), '--mem=' + memory, '--time=12:00:00',
            '--output=' + str(ROOT / 'logs' / (stage + '_%A_%a.log'))]
        if array:
            command.append('--array=' + array)
        if dependencies:
            command.append('--dependency=afterok:' + ':'.join(dependencies))
        command += [str(ROOT / 'run.sh'), stage]
        job = subprocess.check_output(command, text=True).strip().split(';')[0]
        state['jobs'][stage] = dict(job_id=job, command=command)
        receipt.write_text(json.dumps(state, indent=2) + '\n')
        return job

    prep = submit('prepare', 1, '12G', '1-21%8')
    ld = submit('ld', 8, '24G', '1-21%8', [prep])
    annotation = submit('annotate', 1, '16G', '0-2%3', [prep])
    score = submit('score', 1, '16G', '0-63%16', [ld, annotation])
    submit('collect', 1, '16G', dependencies=[score])
    state['status'] = 'submitted'
    receipt.write_text(json.dumps(state, indent=2) + '\n')
    print(receipt.read_text())


if __name__ == '__main__':
    main()
