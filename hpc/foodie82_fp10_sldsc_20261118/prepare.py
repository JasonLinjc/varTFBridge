"""Freeze the same 82 GWAS inputs; extend each FOODIE footprint by 10 bp."""
import csv
import gzip
import hashlib
import importlib.util
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT=Path('/__vartfbridge__/work/varTFBridge')
ORIGINAL=ROOT/'foodie82_pancell_sldsc_20261118'
LEGACY=ROOT/'foodie_pancell21_sldsc_293_recovery_20261113_v3'
spec=importlib.util.spec_from_file_location('legacy_prepare',LEGACY/'prepare.py')
legacy=importlib.util.module_from_spec(spec);spec.loader.exec_module(legacy)
for key in ['RUNS','BED','METRICS','load','write','validated_result','nonempty','log_for']:
    globals()[key]=getattr(legacy,key)
SHARE=ROOT.parent.parent
TAG='FOODIE260818PAN21EXT10'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def ld_ready(stem,bed_sha):
    d=RUNS/'split_annot'/stem
    bed=d/(stem+'.hg38.bed')
    if not bed.is_file() or sha(bed)!=bed_sha:return False
    for chrom in range(1,23):
        prefix=d/(stem+f'.{chrom}')
        if not all(nonempty(Path(str(prefix)+s)) for s in ['.annot','.l2.ldscore.gz','.l2.M','.l2.M_5_50','.log']):return False
        log=Path(str(prefix)+'.log').read_text(errors='replace')
        if 'Analysis finished' not in log or not re.search(r'--ld-wind-cm\s+1(?:\.0)?\s',log):return False
        if f'/LDSCore_file/plink_files_GRCh38/1000G.EUR.hg38.{chrom}' not in log:return False
        with gzip.open(str(prefix)+'.l2.ldscore.gz','rt') as f:
            header=next(f).split()
        if len(header)!=101 or header[-1]!=stem+'L2':return False
    return True


def main(work):
    completion=json.loads((ORIGINAL/'collection/summary.json').read_text())
    assert completion['validated']==3444 and completion['missing']==0
    traits=load(ORIGINAL/'traits.tsv');assert len(traits)==82
    annotations=[r for r in load(BED) if r['annotation']=='FPraw'];assert len(annotations)==21
    sizes={}
    with (SHARE/'databases/golden_path_hg38/hg38.chrom.sizes').open() as f:
        for line in f:
            c,n=line.split();sizes[c]=int(n)
    existing=[]
    for tag in ['FOODIE260818EXT10','FOODIE260818EXT1020']:
        for x in load(RUNS/'beds'/tag/'manifest.tsv'):
            if x['annotation']=='FP10':existing.append((x,RUNS/'beds'/tag/(x['stem']+'.bed3')))
    beddir=RUNS/'beds'/TAG
    beddir.mkdir(exist_ok=False)
    expanded=[];ld_tasks=[]
    for a in annotations:
        src=BED.parent/(a['stem']+'.bed3');assert sha(src)==a['sha256']
        intervals=defaultdict(list)
        for line in src.open():
            c,s,e=line.split();intervals[c].append((max(0,int(s)-10),min(sizes[c],int(e)+10)))
        merged=[]
        for c in sizes:
            chunk=[]
            for s,e in sorted(intervals.get(c,[])):
                if chunk and s<=chunk[-1][1]:chunk[-1][1]=max(chunk[-1][1],e)
                else:chunk.append([s,e])
            merged.extend((c,s,e) for s,e in chunk)
        stem=TAG+'.'+a['cell_slug']+'.FOODIE.FP10.hg38'
        dest=beddir/(stem+'.bed3')
        with dest.open('x') as f:
            for c,s,e in merged:f.write(f'{c}\t{s}\t{e}\n')
        checksum=sha(dest);reuse=None
        for x,p in existing:
            if x['cell']==a['cell'] and x['sha256']==checksum and sha(p)==checksum and ld_ready(x['stem'],checksum):reuse=x;break
        chosen=reuse['stem'] if reuse else stem
        expanded.append(dict(cell=a['cell'],cell_slug=a['cell_slug'],annotation='FP10',stem=chosen,
                             generated_stem=stem,source_file=str(src),source_sha256=a['sha256'],
                             source_intervals=a['output_intervals'],output_intervals=len(merged),
                             output_bp=sum(e-s for c,s,e in merged),sha256=checksum,
                             generated_bed=str(dest),reused_LD=bool(reuse),extension_each_side_bp=10))
        if not reuse:
            for chrom in range(1,23):ld_tasks.append(dict(task_id=len(ld_tasks),cell=a['cell'],annotation='FP10',stem=chosen,chromosome=chrom))
    write(beddir/'manifest.tsv',expanded);write(work/'annotations.tsv',expanded)
    if ld_tasks:write(work/'ld_tasks.tsv',ld_tasks)
    plan(work,expanded,traits,ld_tasks)


def plan(work,expanded,traits,ld_tasks):
    history=defaultdict(list)
    for folder in (RUNS/'results').glob('FOODIE260818EXT*'):
        for p in folder.glob('*_ldsc.results'):history[p.name].append(p)
    tasks=[]
    for a in expanded:
        for t in traits:
            assert nonempty(Path(t['sumstats']))
            name=t['trait']+'_baseline_plus_'+a['stem']+'_ldsc.results'
            row=dict(task_id=len(tasks),panel=t['panel'],cell=a['cell'],cell_slug=a['cell_slug'],annotation='FP10',
                     stem=a['stem'],trait=t['trait'],sumstats=t['sumstats'],
                     expected_result=str(work/'results'/t['panel']/name),prior_result='',legacy_incompatible_count=0)
            candidates=[p for p in history.get(name,[]) if validated_result(p,row)]
            if candidates:
                row['prior_result']=str(candidates[0])
                for p in candidates[1:]:
                    assert load(p)==load(candidates[0]),'Conflicting cached regression outputs'
            tasks.append(row)
    assert len(tasks)==1722 and len({(x['trait'],x['cell']) for x in tasks})==1722
    write(work/'tasks_all.tsv',tasks)
    missing=[x for x in tasks if not x['prior_result']]
    write(work/'tasks_missing.tsv',missing)
    ready={a['cell'] for a in expanded if a['reused_LD']}
    for label,wanted in [('cached',[x for x in missing if x['cell'] in ready]),('new',[x for x in missing if x['cell'] not in ready])]:
        if wanted:
            write(work/f'tasks_{label}.tsv',wanted)
            groups=[dict(indices=','.join(str(i) for i in range(j,min(j+10,len(wanted))))) for j in range(0,len(wanted),10)]
            write(work/f'groups_{label}.tsv',groups)
    preserved=[ORIGINAL/'collection/sldsc_results.tsv',ORIGINAL/'collection/summary.json',ORIGINAL/'traits.tsv',BED]
    write(work/'preservation.tsv',[dict(path=str(p),sha256=sha(p)) for p in preserved])
    inventory=dict(traits=82,cells=21,expected_FP10=1722,extension_each_side_bp=10,
                   reused_LD_cells=sorted(ready),new_LD_cells=len(expanded)-len(ready),new_LD_chromosome_tasks=len(ld_tasks),
                   reused_regressions=len(tasks)-len(missing),new_regressions=len(missing),
                   groups={k:len(load(work/f'groups_{k}.tsv')) for k in ['cached','new'] if (work/f'groups_{k}.tsv').exists()},
                   reference='same hg38 baselineLD v2.2, 1000G EUR and noMHC weights as original 82-trait analysis',
                   comparison='reuse 3444 FPraw/NDRraw results; append 1722 FP10; 5166 total tests',
                   correction_plan='retain original q; primary BH across all 5166 three-annotation tests; provide FP10-only 1722 and paired FP10/NDR 3444 as separately labelled secondary scopes')
    (work/'inventory.json').write_text(json.dumps(inventory,indent=2)+'\n')
    print(json.dumps(inventory,indent=2),flush=True)


if __name__=='__main__':main(Path(sys.argv[1]))
