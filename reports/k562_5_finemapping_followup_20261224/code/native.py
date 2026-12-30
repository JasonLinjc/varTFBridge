"""Re-check joint regional LD against native BED. No individual data are saved."""
from common import *
from itertools import combinations
from collections import Counter
chrom=g[0]['chromosome']
prefix='/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr'+chrom+'_GEL'
assert sum(1 for l in open(prefix+'.fam'))==24986
spec=json.loads(Path('small/'+i+'.eigen.json').read_text())
want={x for r in spec for x in r['config'].split(',')}|{t}
lookup={r['rsid']:r for r in g}
idx={}
with open(prefix+'.bim') as f:
    for j,line in enumerate(f):
        c,x,_,bp,a1,a2=line.split()
        if x in want:
            row=lookup[x]
            assert (c,bp,a1,a2)==tuple(row[h] for h in ('chromosome','position','allele1','allele2')) and x not in idx
            idx[x]=j
assert set(idx)==want
table=np.array([2.,np.nan,1.,0.])[(np.arange(256)[:,None]>>np.arange(0,8,2))&3]
width=(24986+3)//4
raw={};scaled={}
with open(prefix+'.bed','rb') as f:
    assert f.read(3)==bytes([108,27,1])
    for x,j in idx.items():
        f.seek(3+j*width)
        a1=raw[x]=table[np.frombuffer(f.read(width),dtype='u1')].reshape(-1)[:24986]
        mu=np.nanmean(a1)
        assert abs(mu*.5-af[x])<1e-7
        v=np.nan_to_num(a1-mu)
        scaled[x]=v/np.linalg.norm(v)
out=[]
for s in spec:
    if s['rank']!='1':continue
    keys=s['config'].split(',')
    X=np.array([scaled[x] for x in keys])
    A=X@X.T
    w,V=np.linalg.eigh(A)
    assert abs(float(w[0])-s['min_eigen'])<1.e-8
    def mineig(kk):
        if not kk:return None
        M=np.array([scaled[x] for x in kk])
        return float(np.linalg.eigvalsh(M@M.T)[0])
    z={x:float(lookup[x]['z']) for x in keys}
    ext=[]
    for j,lam in enumerate(w[:3]):
        if j and lam>.01:break
        ordering=np.argsort(-abs(V[:,j]))
        group=[keys[k] for k in ordering if abs(V[k,j])>=.2]
        ext.append(dict(run=s['run'],mode=j+1,eigen=float(lam),members=group,
            genotypes=[f'{x}/{mac[x]}' for x in group],target_in_group=t in group,
            group_min_eigen=mineig(group),without_group=mineig([x for x in keys if x not in group]),
            min_eigen_MAC20=mineig([x for x in keys if mac[x]>=20]),min_eigen_MAC50=mineig([x for x in keys if mac[x]>=50]),
            abs_r_target_max=max([abs(float(scaled[t]@scaled[x])) for x in group if x!=t] or [None]),
            eigen_error=abs(float(w[0])-s['min_eigen']),pairs=[f'{a}/{b}/{scaled[a]@scaled[b]:.6f}' for a,b in combinations(group,2)]))
        if len(group)==3:
            vals=np.vstack([raw[x] for x in group])
            complete=np.isfinite(vals).all(axis=0)
            valid=vals[:,complete]
            u=min(range(3),key=lambda k:np.count_nonzero(valid.sum(0)-2*valid[k]))
            ext[-1].update(total_complete=int(complete.sum()),sum_target=group[u],
                     sum_disagreements=int(np.count_nonzero(valid.sum(0)-2*valid[u])),
                     sum_nonzero=int(np.any(valid!=0,axis=0).sum()))
    def init():return [0,0.,0.,0.]
    counter=[init() for _ in ext]
    for r in rows(orig[s['run']]/'output.config',' '):
        C=set(r['config'].split(','))
        for j,e in enumerate(ext):
            if C.issuperset(e['members']):
                counter[j][0]+=1
                counter[j][1]+=float(r['prob'])
                if float(r['h2'])<0:counter[j][2]+=float(r['prob'])
                if t in C:counter[j][3]+=float(r['prob'])
    for e,c in zip(ext,counter):
        e.update(n_configs=c[0],printed_mass=c[1],negative_h2_mass=c[2],with_target_mass=c[3])
        out.append(e)
save('native',out)
