"""Read the original regional fit and only retain requested LD rows and candidate evidence."""
import csv
import json
import math
import re
from pathlib import Path
import sys

out = Path(__file__).resolve().parent
root = out.parent
region = root / 'foodie82_unified_ld_20261113/loci/7823'
sys.path.insert(0,str(root/'rs13066793_rs548069293_liver_followup_20261113'))
from helpers import chr_sequence

def read(path, space=False):
    with (region/path).open() as f:
        if space:
            names=next(f).split()
            return [dict(zip(names,line.split())) for line in f if line.strip()]
        return list(csv.DictReader(f, delimiter='\t'))

def put(name,rows):
    with (out/name).open('x') as f:
        w=csv.DictWriter(f,rows[0],delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

ids=(region/'ld.snplist').read_text().splitlines()
s=read('summary.tsv'); q=read('ld.variant_qc.tsv'); u=read('susie/pip.tsv')
z=read('finemap/input.z',True); freq=read('frequency_qc.tsv')
n=len(ids)
assert len(set(ids))==n and all([x['rsid'] for x in a]==ids for a in [s,q,u,z,freq])
for a,b,c in zip(z,u,s):
    assert all(a[k]==b[k]==c[k] for k in ['allele1','allele2','position'])
fm=read('finemap/output.snp',True)
byid={x['rsid']:x for x in fm}
assert set(byid)==set(ids) and all(ids[int(x['index'])-1]==x['rsid'] for x in fm)
t='rs945631'; lead=min(s,key=lambda x:float(x['p']))['rsid']
anchors=[t,lead]; ai=[ids.index(v) for v in anchors]
master=list(csv.DictReader((region/'finemap/master').open(),delimiter=';'))[0]
assert Path(master['ld']).resolve()==(region/'ld.ld').resolve()
ld={}
with Path(master['ld']).open('rb') as f:
    for i,line in enumerate(f):
        if i in ai:
            arr=list(map(float,line.split()));assert len(arr)==n and all(math.isfinite(v) and abs(v)<=1.000001 for v in arr) and abs(arr[i]-1)<1e-6
            ld[ids[i]]=arr
        if len(ld)==len(anchors):break
assert abs(ld[t][ai[1]]-ld[lead][ai[0]])<1e-6
sets={};probs={}; model={}
for p in sorted((region/'finemap').glob('output.cred*')):
    k=int(p.suffix[5:]);lines=p.read_text().splitlines()
    model[k]=float(lines[0].split()[-1])
    header=next(i for i,s1 in enumerate(lines) if s1.startswith('index '))
    for j in range(1,k+1):
        vals={s1.split()[2*j-1]:float(s1.split()[2*j]) for s1 in lines[header+1:] if s1.strip() and s1.split()[2*j-1]!='NA'}
        sets[k,j]=set(vals);probs[k,j]=vals
k=max(model,key=model.get)
susets={}
for r in read('susie/credible_sets.tsv'):
    susets.setdefault(r['credible_set'],set()).add(r['rsid'])
pick=set(anchors); ancsets={}
for a in anchors:
    cs=[j for j in range(1,k+1) if a in sets[k,j]]
    scs=[j for j in susets if a in susets[j]]
    for c in cs: pick |= sets[k,c]
    for c in scs: pick |= susets[c]
    pick.update(ids[i] for i,x in enumerate(ld[a]) if x*x>=.8)
    ancsets[a]=dict(map_sets=cs,susie_sets=scs)
outrows=[]
for i,v in enumerate(ids):
    if v not in pick:continue
    r=s[i]; chrom='chr'+r['chromosome']; pos=int(r['position'])
    ref=chr_sequence(chrom,pos-1,pos)
    a1,a2=r['allele1'],r['allele2']
    assert ref in (a1,a2) and {a1,a2}<=set('ACGT')
    alt=a2 if a1==ref else a1
    outrows.append(dict(rsid=v,chrom=chrom,pos=pos,ref=ref,alt=alt,A1=a1,beta_A1=r['beta'],p=r['p'],
            r_A1_vs_rs945631=ld[t][i],r2_rs945631=ld[t][i]**2,r_A1_vs_GWAS_lead=ld[lead][i],r2_GWAS_lead=ld[lead][i]**2,
            FINEMAP_PIP=byid[v]['prob'],SuSiE_PIP=u[i]['pip'],FINEMAP_MAP_CS=';'.join(str(j) for j in range(1,k+1) if v in sets[k,j]),
            FINEMAP_alternative_CS=';'.join(f'k{kk}_CS{j}' for (kk,j),members in sets.items() if kk!=k and v in members),
            SuSiE_CS=';'.join(j for j in susets if v in susets[j]),AF_diff=freq[i]['absolute_difference'],
            LD_A1_freq=q[i]['ld_a1_frequency'],LD_missing=q[i]['missing_rate']))
put('genetics.tsv',outrows)
meta=dict(region=str(region),lead=lead,anchors=ancsets,posterior_models=model,LD=json.loads((region/'ld.log').read_text()),
          susie=read('susie/diagnostics.tsv'),log_tail=(region/'finemap/output.log_sss').read_text().split('configurations evaluated')[-1],n_members=len(pick))
(out/'audit.json').write_text(json.dumps(meta,indent=2)+'\n')
print('lead',lead,'members',len(pick),ancsets)
