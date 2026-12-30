"""Repair the cache-header check, preserving the initial preflight snapshot."""
import json
import sys
from pathlib import Path
from prepare import RUNS,ORIGINAL,load,write,ld_ready,plan


def main(root):
    annotations=load(root/'annotations.tsv')
    candidates=[]
    for tag in ['FOODIE260818EXT10','FOODIE260818EXT1020']:
        candidates.extend(x for x in load(RUNS/'beds'/tag/'manifest.tsv') if x['annotation']=='FP10')
    ld_tasks=[]
    for row in annotations:
        row['stem']=row['generated_stem'];row['reused_LD']=False
        for old in candidates:
            if old['cell']==row['cell'] and old['sha256']==row['sha256'] and ld_ready(old['stem'],row['sha256']):
                row['stem']=old['stem'];row['reused_LD']=True;break
        if not row['reused_LD']:
            for chrom in range(1,23):ld_tasks.append(dict(task_id=len(ld_tasks),cell=row['cell'],annotation='FP10',stem=row['stem'],chromosome=chrom))
    assert sum(x['reused_LD'] for x in annotations)==3
    backup=root/'preflight_v1';backup.mkdir()
    for name in ['annotations.tsv','ld_tasks.tsv','tasks_all.tsv','tasks_missing.tsv','tasks_new.tsv','groups_new.tsv','inventory.json','preservation.tsv']:
        p=root/name
        if p.exists():p.rename(backup/name)
    write(root/'annotations.tsv',annotations);write(root/'ld_tasks.tsv',ld_tasks)
    plan(root,annotations,load(ORIGINAL/'traits.tsv'),ld_tasks)
    (root/'preflight_repair.json').write_text(json.dumps(dict(reason='LD score header is stem+L2; result Category is stem+L2_0. Exact cached BEDs and all 22 chromosomes verified; no scientific inputs changed.',old_snapshot=str(backup)),indent=2)+'\n')


if __name__=='__main__':main(Path(sys.argv[1]))
