from common import *
assert i=='9'
checks=[]
for c in rows('receipts/RBC_effects.tsv'):
    if c['member']!='TRUE':continue
    group=list(rows('work/9.su_component2.'+c['effect']+'.tsv'))
    ix=[int(k['index'])-1 for k in group]
    assert [ids[h] for h in ix]==[k['rsid'] for k in group] and t in [ids[h] for h in ix]
    order=set(ix)
    assert sorted(order)==ix
    if len(ix)>500:
        v=abs(np.load(old/'out'/'9.ld.npz')['r'][0,ix])
        checks.append(dict(effect=c['effect'],size=len(ix),min_target_r=float(min(v)),weak_target_partner=ids[ix[v.argmin()]],target_pairs_below=int((v<.5).sum())))
        continue
    matrix=[]
    with (d/'ld.ld').open('rb') as f:
        for j,line in enumerate(f):
            if j in order:
                a=line.split()
                matrix.append([float(a[k]) for k in ix])
            if j==max(ix):break
    A=np.abs(matrix)
    assert np.allclose(A,A.T) and np.all(np.diag(A)==1)
    a,b=np.unravel_index(A.argmin(),A.shape)
    h=ix.index(ids.index(t))
    assert np.allclose(A[h],abs(np.load(old/'out'/'9.ld.npz')['r'][0,ix]))
    assert not any(k['rsid']==t for k in rows('work/9.su/credible_sets.tsv'))
    checks.append(dict(effect=c['effect'],size=len(group),min_r=float(A.min()),weak_pair=[ids[ix[a]],ids[ix[b]]],
        min_target_r=float(min(A[h])),weak_target_partner=ids[ix[A[h].argmin()]],coverage=c['coverage'],
        below_threshold=int(np.triu(A<.5,1).sum()),members=[r['rsid'] for r in group] if len(group)<50 else None))
print(checks)
with open('receipts/RBC_purity.json','x') as f:json.dump(checks,f)
