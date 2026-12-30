"""Check signed target LD against native BED. Export no sample-level values."""
import csv,json,sys
from pathlib import Path
import numpy as np
i=sys.argv[1]
p=next(x for x in csv.DictReader(open('code/panel.tsv'),delimiter='\t') if x['task']==i)
src=Path(p['source'])
g=list(csv.DictReader(open(src/'summary.tsv'),delimiter='\t'))
chrom=g[0]['chromosome']
prefix='/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr'+chrom+'_GEL'
n=0
with open(prefix+'.fam') as fh:
    for l in fh:
        assert l.split()[2:4]==['0','0']
        n+=1
assert n==24986
ids=[r['rsid'] for r in g]
want=set(ids)
index=[]
with open(prefix+'.bim') as f:
    for j,l in enumerate(f):
        c,t,_,pos,a,b=l.split()
        if t in want:
            x=g[len(index)]
            assert (c,t,pos,a,b)==(chrom,x['rsid'],x['position'],x['allele1'],x['allele2']),(t,pos,a,b,x['rsid'],x['allele1'],x['allele2'])
            index.append(j)
assert len(index)==len(ids)
cached=np.load('out/'+i+'.ld.npz')
targets=cached['target'].tolist()
af=np.array([float(r['ld_a1_frequency']) for r in csv.DictReader(open(src/'ld.variant_qc.tsv'),delimiter='\t')])
# Decode each byte once via a four-dosage lookup table.
width=(n+3)//4
table=np.array([2.,np.nan,1.,0.])[(np.arange(256)[:,None]>>np.arange(0,8,2))&3]
def get(batch):
    buf=bytearray()
    for j in batch:
        f.seek(3+width*j)
        buf.extend(f.read(width))
    assert len(buf)==len(batch)*width
    X=table[np.frombuffer(buf,dtype='u1')].reshape(len(batch),-1)[:,:n]
    mu=np.nanmean(X,axis=1)
    X-=mu[:,None]
    X[np.isnan(X)]=0.
    X/=np.sqrt(np.einsum('ij,ij->i',X,X))[:,None]
    return X,mu*.5
with open(prefix+'.bed','rb') as f:
    assert f.read(3)==bytes([108,27,1])
    A,_=get([index[ids.index(t)] for t in targets])
    dfreq=0.
    difference=np.zeros(len(targets))
    for j in range(0,len(index),256):
        X,actual=get(index[j:j+256])
        dfreq=max(dfreq,np.max(np.abs(actual-af[j:j+256])))
        observed=A@X.T
        difference=np.maximum(difference,np.max(np.abs(observed-cached['r'][:,j:j+256]),axis=1))
assert dfreq<1e-7 and np.all(difference<1e-6)
result=dict(locus_id=p['locus'],n_variants=len(ids),n_reference=n,reference=prefix,max_af_diff=dfreq,rows=dict(zip(targets,difference.tolist())))
print(result)
with open('small/'+i+'.native.json','x') as f:json.dump(result,f)
