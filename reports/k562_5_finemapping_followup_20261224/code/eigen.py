from common import *
from itertools import islice
def diagnose(folders):
    pos={x:j for j,x in enumerate(ids)}
    configs=[(name,r) for name,path in folders.items() for r in islice(rows(path/'output.config',' '),5)]
    pool=sorted({x for _,r in configs for x in r['config'].split(',')},key=pos.get)
    ind=[pos[k] for k in pool]
    want=set(ind)
    R=[]
    with (d/'ld.ld').open('rb') as f:
        for j,line in enumerate(f):
            if j in want:
                parts=line.split()
                R.append([float(parts[h]) for h in ind])
            if j==ind[-1]:break
    R=np.array(R)
    assert np.allclose(R,R.T) and np.all(np.diag(R)==1)
    result=[]
    for name,c in configs:
        keys=c['config'].split(',')
        kk=[pool.index(x) for x in keys]
        A=R[np.ix_(kk,kk)]
        w,V=np.linalg.eigh(A)
        Z=np.array([float(g[pos[k]]['z']) for k in keys])
        E=np.eye(len(keys))
        zmin=abs(float(Z@V[:,0]))
        top=int(abs(V[:,0]).argmax())
        after=[float(np.linalg.eigvalsh(A[np.ix_(mask,mask)])[0]) for mask in E==0] if len(keys)>1 else []
        u=int(np.argmax(after)) if after else None
        component=[]
        for j in np.argsort(-abs(V[:,0]))[:4]:
            x=keys[j]
            gw=float(g[pos[x]]['effect_allele_frequency'])
            component.append('%s|%s|%.7g|%.7g|%.7g|%.7g'%(x,mac[x],gw,af[x],Z[j],V[j,0]))
        result.append(dict(run=name,rank=c['rank'],prob=c['prob'],log10bf=c['log10bf'],k=c['k'],contains_target=t in keys,
           min_MAC=min(mac[x] for x in keys),below20=sum(mac[x]<20 for x in keys),below50=sum(mac[x]<50 for x in keys),
           max_abs_af_diff=max(abs(float(g[pos[x]]['effect_allele_frequency'])-af[x]) for x in keys),
           max_pair_abs_r=float(abs(A-E).max()),min_eigen=float(w[0]),condition=float(w[-1]/w[0]) if w[0]>0 else None,
           z_projection=zmin,standardized=zmin/math.sqrt(w[0]) if w[0]>1e-10 else None,
           strongest_loading=keys[top],best_single_removal=keys[u] if after else None,min_eigen_after=max(after) if after else None,
           top_loadings=component,config=c['config']))
    return result
if __name__=='__main__':save('eigen',diagnose(orig))
