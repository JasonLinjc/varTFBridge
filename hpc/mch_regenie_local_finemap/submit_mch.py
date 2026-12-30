#!/usr/bin/env python3
"""Submit source-specific selection, per-chromosome preparation, then bounded loci."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import pandas as pd

SLURM = Path('/__vartfbridge__/slurm')


def sbatch(root, name, args, script, extras):
    result = subprocess.check_output([str(SLURM/'sbatch'), '--parsable', f'--chdir={root}',
        f'--job-name=mch25k_{name}', f'--output={root}/logs/{name}.%A_%a.out',
        f'--error={root}/logs/{name}.%A_%a.err', *args, str(root/'workflow'/script), str(root), *extras], text=True).strip()
    if not result.isdigit():
        raise RuntimeError(f'Ambiguous submission response; inspect scheduler before retry: {result}')
    return result


def submit(root):
    metadata = root/'run_metadata/submission.json'
    if metadata.exists():
        raise FileExistsError('Existing submission; do not duplicate')
    for name in ['run_metadata','logs','qc','raw','loci','manifests','collected']:
        (root/name).mkdir(exist_ok=True)
    lines = [hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p)
             for p in sorted((root/'workflow').iterdir()) if p.is_file()]
    (root/'run_metadata/workflow.sha256').write_text('\n'.join(lines)+'\n')
    state = dict(root=str(root), jobs={}, state='SUBMITTING_HELD', source='MCH REGENIE 2025-08-06',
                 ld='Native hg38 UKB25K EUR, 24986 people; differs from GCTB UKB10K LD',
                 candidate_status='Preliminary until convergence, LD mismatch and sensitivity review')
    def save():
        metadata.write_text(json.dumps(state, indent=2)+'\n')
    save()
    for name, resources, dep in [
        ('select', ['--hold','--partition=cpu1,cpu2','--cpus-per-task=4','--mem=48G','--time=04:00:00'], None),
        ('chromosome', ['--partition=cpu1,cpu2','--cpus-per-task=4','--mem=48G','--time=04:00:00','--array=1-22%4'], 'select'),
        ('dispatch', ['--partition=cpu1,cpu2','--cpus-per-task=1','--mem=8G','--time=01:00:00'], 'chromosome')]:
        if dep:
            resources.append('--dependency=afterok:'+state['jobs'][dep])
        state['jobs'][name] = sbatch(root,name,resources,'stage.sh',[name])
        save()
    subprocess.check_call([str(SLURM/'scontrol'),'release',state['jobs']['select']])
    state['state']='RELEASED'
    save()
    print(json.dumps(state, indent=2), flush=True)


def dispatch(root):
    meta = root/'run_metadata/locus_submission.json'
    if meta.exists():
        raise FileExistsError('Locus submission already recorded; do not duplicate')
    data = pd.concat([pd.read_csv(root/f'manifests/chr{c}.tsv',sep='\t') for c in range(1,23)],ignore_index=True)
    if data.locus_id.duplicated().any():
        raise ValueError('Duplicate locus IDs')
    data['task_id']=range(len(data))
    data.to_csv(root/'manifests/all_loci.tsv',sep='\t',index=False)
    deferred = data.loc[(data.n_variants_raw<2)|(data.n_variants_raw>50000)].copy()
    deferred['reason']=deferred.n_variants_raw.map(lambda n:'fewer_than_two_matched_variants' if n<2 else 'over_50000_requires_large_region_plan_not_truncated')
    deferred.to_csv(root/'manifests/deferred_loci.tsv',sep='\t',index=False)
    state=dict(total_loci=len(data), deferred_loci=len(deferred), jobs={}, state='SUBMITTING_HELD', bins={})
    def save(): meta.write_text(json.dumps(state,indent=2)+'\n')
    save()
    for label,mask,resources in [
        ('standard',data.n_variants_raw.between(2,15000),['--partition=cpu1,cpu2','--cpus-per-task=8','--mem=96G','--time=3-00:00:00']),
        ('large',data.n_variants_raw.between(15001,50000),['--partition=sugon','--cpus-per-task=16','--mem=384G','--time=7-00:00:00'])]:
        sub=data.loc[mask].copy()
        state['bins'][label]=len(sub)
        if sub.empty: continue
        sub['task_id']=range(len(sub))
        manifest=root/f'manifests/{label}.tsv'
        sub.to_csv(manifest,sep='\t',index=False)
        limit=8 if label=='standard' else 2
        state['jobs'][label]=sbatch(root,label,['--hold',*resources,f'--array=0-{len(sub)-1}%{limit}'],'locus.sh',[str(manifest)])
        save()
    ids=list(state['jobs'].values())
    if ids:
        state['jobs']['collect']=sbatch(root,'collect',['--partition=cpu1,cpu2','--cpus-per-task=2','--mem=64G','--time=06:00:00',
            '--dependency=afterany:'+':'.join(ids)],'stage.sh',['collect'])
        save()
        for job in ids:
            subprocess.check_call([str(SLURM/'scontrol'),'release',job])
    state['state']='RELEASED'
    save()
    print(json.dumps(state,indent=2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['submit','dispatch'])
    parser.add_argument('--root',type=Path,required=True)
    args=parser.parse_args()
    submit(args.root.resolve()) if args.stage=='submit' else dispatch(args.root.resolve())
