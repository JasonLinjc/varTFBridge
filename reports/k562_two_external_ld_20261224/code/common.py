from pathlib import Path
import csv, sys, json, hashlib, os, math, re
import numpy as np
def rows(path,delim='\t'):
    with open(path) as f:
        yield from csv.DictReader(f,delimiter=delim,skipinitialspace=True)
def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def save(name,obj):
    with open('small/'+i+'.'+name+'.json','x') as f:json.dump(obj,f,allow_nan=False)
i=sys.argv[1]
a=next(r for r in rows('code/panel.tsv') if r['task']==i)
d=Path(a['source'])
t=a['rsid']
old=Path('../k562_44_finemapping_qc_20261224')
m=json.loads((old/'small'/(i+'.ld.json')).read_text())
n=int(a['n'])
N=int((d/'finemap/master').read_text().splitlines()[1].split(';')[6])
assert n==m['n'] and N==int(m['n_median']) and m['locus']==a['locus']
g=list(rows(d/'summary.tsv'))
ids=[x['rsid'] for x in g]
assert len(set(ids))==len(ids)==n and ids==(d/'ld.snplist').read_text().split()
assert sha(d/'summary.tsv')==m['summary_sha256'] and sha(d/'ld.snplist')==m['ids_sha256']
q=list(rows(d/'ld.variant_qc.tsv'))
assert [x['rsid'] for x in q]==ids
mac={}
af={}
for x in q:
    f=af[x['rsid']]=float(x['ld_a1_frequency'])
    v=2*24986*(1-float(x['missing_rate']))*min(f,1-f)
    assert abs(round(v)-v)<1e-5
    mac[x['rsid']]=round(v)
assert mac[t]>=50
def sub(b):return Path('work')/(i+'.m'+str(b))
orig={'base':d/'finemap','repeat':old/'out'/(i+'.k10'),'higher':old/'out'/(i+'.k15')}
fields=['rsid','chromosome','position','allele1','allele2','maf','beta','se']
z=(d/'finemap/input.z').read_bytes().splitlines(keepends=True)
assert len(z)==n+1 and z[0].decode().split()==fields
for r,x in zip(g,z[1:]):
    vals=x.decode().split()
    assert vals[:5]==[r[k] for k in fields[:5]]
    assert all(math.isclose(float(r[k]),float(w),rel_tol=1.e-5,abs_tol=1e-9) for k,w in zip(fields[5:],vals[5:]))
