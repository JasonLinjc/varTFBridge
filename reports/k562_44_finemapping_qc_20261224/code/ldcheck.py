import hashlib, csv, sys, json, os
from pathlib import Path
import numpy as np
task=sys.argv[1]
panel=[x for x in csv.DictReader(open('code/panel.tsv'),delimiter='\t') if x['task']==task]
a=panel[0]
src=Path(a['source'])
loc=a['locus']
n=int(a['n'])
rsp=Path('../k562_210_rsparsepro_20261125/results')/loc
info=json.loads((rsp/'inputs.json').read_text())
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
ids=(src/'ld.snplist').read_text().split()
assert len(ids)==n==len(set(ids))==info['n']
assert info['ids_sha256']==digest(src/'ld.snplist') and info['summary_sha256']==digest(src/'summary.tsv')
g=list(csv.DictReader(open(src/'summary.tsv'),delimiter='\t'))
assert ids==[r['rsid'] for r in g]
q=json.loads((src/'ld_summary_qc.json').read_text())
assert q['ld_reference_n']==24986 and 'A1' in q['allele_order']
R=np.empty((n,n))
sha=hashlib.sha256()
with open(src/'ld.ld','rb') as f:
    for i,line in enumerate(f):
        sha.update(line)
        row=np.fromstring(line,sep=" ")
        assert len(row)==n and np.isfinite(row).all()
        R[i]=row
assert i+1==n and sha.hexdigest()==info['ld_sha256']
err=max(float(np.max(np.abs(R[j:j+96]-R[:,j:j+96].T))) for j in range(0,n,96))
diag=float(np.max(abs(np.diag(R)-1)))
mx=float(max(R.max(),-R.min()))
assert err<1e-6 and diag<1e-6 and mx<=1.000001
target=[r['rsid'] for r in panel]
if 'rs649540' in target:target.append('rs563995')
if 'rs187500777' in target:target.append('rs182898363')
ix=[ids.index(t) for t in target]
np.savez('out/'+task+'.ld.npz',target=target,r=R[ix])
data=dict(locus=loc,n=n,ld_sha256=sha.hexdigest(),ids_sha256=info['ids_sha256'],summary_sha256=info['summary_sha256'],max_abs_r=mx,max_diag_error=diag,max_asym=err,targets=target,nref=q["ld_reference_n"],orientation=q["allele_order"],n_min=q['n_min'],n_max=q['n_max'],n_median=q['median_n'],allele_freq_diff_max=q['max_frequency_difference'])
Path('small/'+task+'.ld.json').write_text(json.dumps(data))
print(data)
