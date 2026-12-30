from common import *
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar
R=np.empty((n,n))
h=hashlib.sha256()
with open(d/'ld.ld','rb') as f:
    for j,line in enumerate(f):
        h.update(line)
        R[j]=np.fromstring(line,sep=' ')
assert j+1==n and h.hexdigest()==m['ld_sha256'] and np.all(np.isfinite(R))
print(n,'loaded',flush=True)
val,U=eigh(R.T,lower=True,driver='evd',overwrite_a=True,check_finite=False)
del R
spectrum=dict(lambda_min=float(val[0]),lambda_max=float(val[-1]),negative=int((val< -1e-8).sum()),below_tol=int((val<1e-8).sum()))
print(spectrum,flush=True)
val[val<1e-8]=0
Z=np.array([float(x['z']) for x in g])
Z*=np.sqrt((N-1)/(Z**2+N-2))
u=U.T@Z
assert abs(float(u@u-Z@Z))<1.e-5
def loss(s):
    v=(1-s)*val+s
    return .5*(np.log(v).sum()+(u**2/v).sum())
fit=minimize_scalar(loss,method='bounded',bounds=(0.,1.),options={'xatol':1e-11})
assert fit.success and 0<fit.x<1 and fit.fun<=min(loss(v) for v in np.linspace(.001,1,1000))+1e-6
aidx=ids.index(t)
hist=json.loads((old/'small'/(i+'.cond.json')).read_text())[t]
def residual(s,full=False):
    w=1/((1-s)*val+s)
    if not full:
        v=U[aidx]
        return float((v@(w*u))/np.sqrt(v**2@w))
    diag=np.empty(n)
    for j in range(0,n,512):diag[j:j+512]=(U[j:j+512]**2)@w
    return (U@(w*u))/np.sqrt(diag)
diff=max(abs(hist['resid_s'+str(v)]-residual(v)) for v in (.01,.05,.1))
assert diff<1e-5,diff
res=residual(fit.x,True)
assert np.isfinite(res).all()
j=int(np.argmax(abs(res)))
out=dict(**spectrum,n=n,N=N,s=float(fit.x),target_resid=float(res[aidx]),n_ge5=int((abs(res)>=5).sum()),
         worst=ids[j],worst_MAC=mac[ids[j]],worst_resid=float(res[j]),max_delta_cholesky=diff)
ids_interest={x for r in json.loads(Path('small/'+i+'.native.json').read_text()) for x in r['members']}
out['group_residuals']=[x+'/'+str(round(float(res[ids.index(x)]),5)) for x in sorted(ids_interest)]
save('rss',out)
print(out)
