"""Version-pinned, paginated audit of the frozen 984 FOODIE footprint variants."""
import concurrent.futures as cf
import csv
import gzip
import hashlib
import json
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

D=Path(__file__).resolve().parent
ROOT=D.parent
COL=ROOT/"foodie82_finemap_cells_20261120/collection"
HITS=COL/"finemap_footprint_hits.tsv.gz"
sys.path.insert(0,str(ROOT/"cs210_opentargets_20261105/skill/skills/opentargets-skill/scripts"))
from opentargets_graphql import execute


def rows(p):
    with (gzip.open(p,"rt") if p.suffix==".gz" else p.open()) as f:
        return list(csv.DictReader(f,delimiter="\t"))


def save(p, data):
    p.parent.mkdir(exist_ok=True,parents=True)
    tmp=p.with_suffix(".tmp")
    tmp.write_text(json.dumps(data,separators=(",",":")))
    tmp.replace(p)


def ask(tag, query):
    path=D/"cache"/(tag+".json")
    if path.exists():
        return json.loads(path.read_text())["data"]
    for attempt in range(3):
        raw=D/"raw"/f"{tag}.{time.time_ns()}.json"
        result=execute(dict(query=query,save_raw=True,raw_output_path=str(raw),timeout_sec=60,max_items=3,max_depth=3))
        save(raw.with_suffix(".receipt"),result)
        if result["ok"]:
            path.parent.mkdir(exist_ok=True)
            path.hardlink_to(raw)
            return json.loads(path.read_text())["data"]
        time.sleep(1+attempt)
    raise RuntimeError(f"{tag}: {result.get('error')}")


def group(lst,n):
    return [lst[i:i+n] for i in range(0,len(lst),n)]


def requests(tasks, fn, batch, workers=5):
    """Bisect rejected batches and retain successful pages for safe resume."""
    output={}
    def run(g):
        tag, fields=fn(g)
        try:
            data=ask(tag,"query {"+fields+"}")
        except RuntimeError:
            if len(g)==1:raise
            m=len(g)//2
            return {**run(g[:m]),**run(g[m:])}
        return {tuple(row):data[f"a{i}"] for i,row in enumerate(g)}
    with cf.ThreadPoolExecutor(workers) as pool:
        futures=[pool.submit(run,g) for g in group(tasks,batch)]
        for i,f in enumerate(cf.as_completed(futures),1):
            output.update(f.result())
            if i%15==0 or i==len(futures):print("batches",i,len(futures),flush=True)
    return output


def token(label,g):
    return label+"_"+hashlib.sha256(json.dumps(g).encode()).hexdigest()[:22]


def members():
    hits=rows(HITS)
    ids=sorted({r['variant_key'].replace(':','_').replace('>','_') for r in hits})
    assert len(ids)==984 and len(hits)==1769
    size=150
    def make(g):
        fields=[]
        for i,(vid,page) in enumerate(g):
            fields.append(f'a{i}:variant(variantId:"{vid}"){{id rsIds mostSevereConsequence{{id label}} credibleSets(studyTypes:[gwas],page:{{index:{page},size:{size}}}){{count rows{{studyLocusId study{{id traitFromSource traitFromSourceMappedIds}}}}}}}}')
        return token("members_v1",g)," ".join(fields)
    a=requests([(v,0) for v in ids],make,5)
    extra=[(v,p) for (v,_),o in a.items() if o for p in range(1,(o['credibleSets']['count']+size-1)//size)]
    a.update(requests(extra,make,5))
    for vid in ids:
        v=a[vid,0]
        if v:
            n=v['credibleSets']['count']
            records=[]
            for p in range(max(1,(n+size-1)//size)):
                obj=a[vid,p]
                assert obj['id']==vid and obj['credibleSets']['count']==n
                records+=obj['credibleSets']['rows']
            assert len(records)==n==len({x['studyLocusId'] for x in records}),(vid,n,len(records))
            v=dict(v,credibleSets=dict(count=n,rows=records))
        save(D/'members'/(vid+'.json'),v)
    print("COMPLETE memberships",len(ids),len(extra),flush=True)


if __name__=='__main__':
    members()
