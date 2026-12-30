from common import *
import operator
src=json.load(open(f'small/{i}.source.json'))
v=np.load(f'work/verified.{i}.dose.npz')
J=v['J'];D=v['D']
assert (np.diff(J)>0).all() and D.shape==(len(J),489)
pg=ids.index(t); bp=int(g[pg]['position'])
idx=J.tolist().index(pg)
assert (D>=0).all() and (D<=2).all()
ac=D.sum(1)
B=np.minimum(ac,978-ac)
mask=np.minimum(B,[mac[ids[j]] for j in J])>=10
near=mask & np.array([abs(int(g[j]['position'])-bp)<=100000 for j in J])
X=D-D.mean(1)[:,None]
X/=np.linalg.norm(X,axis=1)[:,None]
summary=(d/'summary.tsv').read_bytes().splitlines(keepends=True)
assert len(summary)==n+1
slices={}; stats=[]
for scope,mk in [('primary',mask),('local',near),('broad',B>0)]:
    sel=np.where(mk)[0]
    assert idx in sel and len(sel)>1
    ordered=J[sel]
    base=Path(f'work/{i}.{scope}')
    base.mkdir()
    for name,raw in [('input.z',z),('summary.tsv',summary)]:
        with (base/name).open('xb') as f:
            f.write(raw[0]);f.writelines(raw[j+1] for j in ordered)
    for ref in ['kg','uk']:(base/ref).mkdir()
    assert all(int(j) in ordered for j in [pg])
    r=dict(scope=scope,n=len(sel),z=sha(base/'input.z'),summary=sha(base/'summary.tsv'),n_median=float(np.median([float(g[j]['n']) for j in ordered])),N=N,
       target_index=int(list(ordered).index(pg)+1),min_mac=int(min(B[sel])),af_gap05=int(sum(abs(ac[x]/978-af[ids[J[x]]])>=.05 for x in sel)))
    stats.append(r)
    slices[scope]=(base,sel,ordered,operator.itemgetter(*ordered),set(ordered),(base/'uk/ld.ld').open('xb'),hashlib.sha256(),r)
    print(r,flush=True)
h=hashlib.sha256()
with (d/'ld.ld').open('rb') as fin:
    for j,line in enumerate(fin):
        h.update(line)
        if j not in slices['broad'][4]:continue
        fields=line.split()
        assert len(fields)==n and float(fields[j])==1
        for _,_,_,take,keep,out,hh,_ in slices.values():
            if j in keep:
                data=b' '.join(take(fields))+b'\n';out.write(data);hh.update(data)
assert j+1==n and h.hexdigest()==m['ld_sha256']
for base,sel,ordered,take,keep,out,hh,r in slices.values():
    out.close()
    r['uk_ld']=hh.hexdigest()
    kg=base/'kg/ld.ld'
    Y=X[sel,:].copy()
    nr=len(Y)
    print('kg',base,nr,flush=True)
    with kg.open('xb') as f:
        for start in range(0,nr,512):
            values=Y[start:start+512]@Y.T
            assert abs(values).max()<=1+1e-12
            values=np.clip(values,-1.,1.)
            values[np.abs(values)<1.e-15]=0.
            u=np.arange(len(values))
            assert np.allclose(values[u,start+u],1.)
            values[u,start+u]=1.
            np.savetxt(f,values,fmt='%.15g')
    r['kg_ld']=sha(kg)
    for ref in ('kg','uk'):
        (base/ref/'hashes').write_text(r[ref+'_ld']+'  ld.ld\n'+r['z']+'  ../input.z\n'+r['summary']+'  ../summary.tsv\n')
    print(r,flush=True)
save('matrices',dict(source=m['ld_sha256'],branches=stats))
