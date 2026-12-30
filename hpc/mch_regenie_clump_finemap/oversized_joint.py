#!/usr/bin/env python3
"""Prepare and gate full-region, high-memory recovery without altering old runs."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

SLURM = '/__vartfbridge__/slurm/'


def render(name, text):
    if name == 'ld_for_locus.py':
        assert "'--max-variants', '50000'" in text
        text = text.replace("'--max-variants', '50000'", "'--max-variants', '150000'")
    if name == 'locus.sh':
        assert '"$NVAR" -le 50000' in text
        text = text.replace('"$NVAR" -le 50000','"$NVAR" -le 150000')
    if name == 'run_susie.R':
        # R integer multiplication overflows above 46,340 variants. Use double
        # arithmetic for long-vector lengths while retaining matrix dimensions.
        assert 'p <- nrow(dat)' in text
        text = text.replace('p <- nrow(dat)', 'p <- as.double(nrow(dat))')
    return text


def setup(source, root, code):
    if root.exists():
        raise FileExistsError('Recovery root exists; inspect rather than duplicate')
    root.mkdir()
    (root/'logs').mkdir()
    manifest=[]
    for old in sorted((source/'traits').iterdir()):
        with (old/'manifests/deferred_loci.tsv').open() as f:
            rows=list(csv.DictReader(f,delimiter='\t'))
        if not rows:continue
        if any(not 50000<int(r['n_variants_raw'])<=150000 for r in rows):
            raise ValueError('Unexpected deferred-region size')
        new=root/'traits'/old.name
        for d in ['workflow','loci','qc','manifests','run_metadata','collected','logs']:
            (new/d).mkdir(parents=True,exist_ok=True)
        for path in (old/'workflow').iterdir():
            if not path.is_file():continue
            if path.suffix not in ['.py','.sh','.R']:continue
            text=render(path.name,path.read_text())
            if path.suffix=='.py':compile(text,path.name,'exec')
            (new/'workflow'/path.name).write_text(text)
        for shell in ['locus.sh','stage.sh']:
            subprocess.run(['bash','-n',str(new/'workflow'/shell)],check=True)
        hashes=[hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p)
                for p in sorted((new/'workflow').iterdir()) if p.is_file()]
        (new/'run_metadata/workflow.sha256').write_text('\n'.join(hashes)+'\n')
        fields=[k for k in rows[0] if k!='reason']
        for i,row in enumerate(rows):
            dest=new/'loci'/row['locus_id'];dest.mkdir()
            for filename in ['summary.raw.tsv','variants.extract']:
                shutil.copy2(old/'loci'/row['locus_id']/filename,dest/filename)
            row={k:row[k] for k in fields};row['task_id']=i
            manifest.append(dict(trait=old.name,locus_id=row['locus_id'],root=str(new),
                                 local_index=i,variants=int(row['n_variants_raw'])))
            rows[i]=row
        with (new/'manifests/all_loci.tsv').open('w') as f:
            writer=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n')
            writer.writeheader();writer.writerows(rows)
    if len(manifest)!=15 or len({r['trait'] for r in manifest})!=14:
        raise ValueError('Expected exactly 15 oversized regions across 14 traits')
    manifest.sort(key=lambda r:(r['trait']!='MCH',r['trait'],r['locus_id']))
    (root/'tasks.json').write_text(json.dumps(manifest,indent=2)+'\n')
    hashes=[hashlib.sha256((code/p).read_bytes()).hexdigest()+'  '+str(code/p)
            for p in ['oversized_joint.py','oversized_joint.sh']]
    (root/'launcher.sha256').write_text('\n'.join(hashes)+'\n')
    state=dict(state='SUBMITTING_HELD',jobs={},tasks=manifest,
        policy='Full intervals and all eligible variants; same genotype QC; no LD splitting or truncation',
        resources='64 CPUs, 2400 GB RAM, fat partition, 14 days; MCH pilot gates remaining 14 regions, maximum 2 concurrent',
        model='Existing SuSiE L=10 / FINEMAP kmax=10 for comparability, not certification of causal-count adequacy',
        limitation='Full-region feasibility pilot; long-vector and FINEMAP scaling require observed validation. Search, convergence and k-limit review remain mandatory.')
    def save():(root/'submission.json').write_text(json.dumps(state,indent=2)+'\n')
    save()
    def submit(label,args,mode):
        result=subprocess.check_output([SLURM+'sbatch','--parsable','--hold',
            f'--job-name=eryjoint_{label}',f'--output={root}/logs/{label}.%A_%a.out',
            f'--error={root}/logs/{label}.%A_%a.err',*args,str(code/'oversized_joint.sh'),
            str(code),str(root),mode],text=True).strip()
        if not result.isdigit():raise RuntimeError('Ambiguous submission: '+result)
        state['jobs'][label]=result;save();return result
    resources=['--partition=fat','--cpus-per-task=64','--mem=2400G','--time=14-00:00:00']
    pilot=submit('pilot',[*resources,'--array=0-0'],'run')
    panel=submit('remaining',[*resources,'--array=1-14%2','--dependency=afterok:'+pilot],'run')
    submit('collect',['--partition=cpu1,cpu2','--cpus-per-task=2','--mem=64G',
           '--time=12:00:00','--dependency=afterany:'+panel],'collect')
    for jid in state['jobs'].values():subprocess.check_call([SLURM+'scontrol','release',jid])
    state['state']='RELEASED_PILOT_GATED';save()
    print(json.dumps(state,indent=2),flush=True)


def run(root,index):
    import os
    task=json.loads((root/'tasks.json').read_text())[index]
    trait=Path(task['root'])
    env=dict(os.environ,SLURM_ARRAY_TASK_ID=str(task['local_index']))
    subprocess.run(['bash',str(trait/'workflow/locus.sh'),str(trait),
                    str(trait/'manifests/all_loci.tsv')],env=env,check=True)
    # A pilot must execute both methods successfully before other large jobs start.
    if not (trait/'loci'/task['locus_id']/'execution.complete').exists():
        raise RuntimeError('Missing joint completion marker')


def collect(root):
    import sys
    for trait in sorted((root/'traits').iterdir()):
        subprocess.run([sys.executable,str(trait/'workflow/collect_mch.py'),'--root',str(trait)],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['setup','run','collect'])
    p.add_argument('--source',type=Path)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--code',type=Path)
    p.add_argument('--index',type=int)
    a=p.parse_args()
    if a.stage=='setup':setup(a.source,a.root,a.code)
    elif a.stage=='run':run(a.root,a.index)
    else:collect(a.root)
