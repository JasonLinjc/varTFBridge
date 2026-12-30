#!/usr/bin/env python3
"""Reuse bounded submission with distinct clump stages and job names."""
import argparse
from pathlib import Path
import subprocess
import submit_mch


def sbatch(root, name, args, script, extras):
    if name in ('select', 'chromosome', 'dispatch'):
        script = 'stage_clump.sh'
    result = subprocess.check_output([str(submit_mch.SLURM/'sbatch'), '--parsable',
        f'--chdir={root}', f'--job-name=mchclump_{name}',
        f'--output={root}/logs/{name}.%A_%a.out',
        f'--error={root}/logs/{name}.%A_%a.err', *args,
        str(root/'workflow'/script), str(root), *extras], text=True).strip()
    if not result.isdigit():
        raise RuntimeError(f'Ambiguous submission response: {result}')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    args = parser.parse_args()
    (args.root/'clumps').mkdir(exist_ok=True)
    submit_mch.sbatch = sbatch
    submit_mch.submit(args.root)
