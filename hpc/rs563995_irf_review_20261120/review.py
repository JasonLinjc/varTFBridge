"""Inspect one archived IRF fit. All LD rows are streamed once, with no model fit."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

d, out = map(Path, sys.argv[1:])
target, proxy = 'rs563995', 'rs649540'


def read(path, sep='\t', **kwargs):
    return pd.read_csv(d/path, sep=sep, **kwargs)


def save(df, name):
    df.to_csv(out/(name+'.tsv'), sep='\t', index=False, na_rep='NA')


s = read('summary.tsv').set_index('rsid')
su = read('susie/pip.tsv').set_index('rsid')
fm = read('finemap/output.snp', r'\s+').sort_values('index').set_index('rsid')
fz = read('finemap/input.z', r'\s+').set_index('rsid')
ldqc = read('ld.variant_qc.tsv').set_index('rsid')
n = len(s)
assert n == 20856 and s.index.is_unique and list(s.index) == (d/'ld.snplist').read_text().split()
for f in (su, fm, fz, ldqc):
    assert f.index.equals(s.index)
for f in (su, fm, fz):
    for c in ('position','allele1','allele2'):
        assert f[c].equals(s[c])
    for c in ('beta','se'):
        assert np.allclose(f[c],s[c],rtol=1e-4,atol=1e-9)
assert np.allclose(s.z,s.beta/s.se) and np.allclose(s.z,su.z)
s['SuSiE_PIP'] = su.pip
s['FINEMAP_PIP'] = fm.prob
s['abs_AF_diff'] = abs(s.effect_allele_frequency-ldqc.ld_a1_frequency)
s['MAC'] = (2*(24986-np.rint(24986*ldqc.missing_rate))*np.minimum(ldqc.ld_a1_frequency,1-ldqc.ld_a1_frequency)).round().astype(int)
s['edge_distance'] = np.minimum(s.position-s.position.min(),s.position.max()-s.position)
cols = ['position','allele1','allele2','z','effect_allele_frequency','abs_AF_diff','MAC','edge_distance','SuSiE_PIP','FINEMAP_PIP']
save(s.loc[(s.SuSiE_PIP>=.1)&(s.edge_distance<100000),cols].reset_index(),'boundary_triggers')
meta = dict(source=str(d), n=n, fitted_start=int(s.position.min()), fitted_end=int(s.position.max()),
            n_mac_below50=int((s.MAC<50).sum()), n_AF_diff_over_01=int((s.abs_AF_diff>.01).sum()),
            max_abs_AF_diff=float(s.abs_AF_diff.max()),RSS_status='pending_large_locus')
local = {s.index.get_loc(x):x for x in [target,proxy]}
z = s.z.to_numpy()
good = ((s.MAC>=50)&(s.abs_AF_diff<=.01)).to_numpy()
checks, anchor = [], {}
# Highest-|r| eligible proxy, one directed comparison per eligible index SNP.
# Pair diagnostic is descriptive in a region with multiple signals and overlapping samples.
with (d/'ld.ld').open('rb') as mat:
    for i,line in enumerate(mat):
        a = np.fromstring(line,sep=' ')
        assert len(a)==n and np.isfinite(a).all() and abs(a[i]-1)<1e-6 and np.max(np.abs(a))<1.000001
        if i in local:
            anchor[local[i]]=a.copy()
        if not good[i]:
            continue
        a[i]=0
        ab = np.where(good,abs(a),0)
        j = int(ab.argmax())
        if ab[j]**2 < .8:
            continue
        r = a[j]
        delta = float(z[i]-r*z[j])
        residual = delta/np.sqrt(1-r*r) if abs(r)<.999999 else None
        checks.append([s.index[i],s.index[j],r,delta,residual])
assert i+1==n
pair = pd.DataFrame(checks,columns=['rsid','partner','r','z_minus_rz','standardized_residual'])
pair['abs_residual']=abs(pair.standardized_residual)
save(pair.nlargest(15,'abs_residual'),'regional_proxy_extremes')
meta.update(regional_partner_rows=len(pair),regional_regular_rows=int(pair.abs_residual.notna().sum()),
            regional_near_perfect=int(pair.abs_residual.isna().sum()),
            near_perfect_abs_delta_max=float(pair.loc[pair.abs_residual.isna(),'z_minus_rz'].abs().max()),
            regular_abs_residual_gt3=int((pair.abs_residual>3).sum()),
            regular_abs_residual_gt5=int((pair.abs_residual>5).sum()),
            max_abs_residual=float(pair.abs_residual.max()))
for name,a in anchor.items():
    s['r_to_'+name]=a
    mask=(abs(a)**2>=.8)&(s.index!=name)
    save(s.loc[mask,cols+['r_to_'+name]].reset_index(),'proxies_'+name)
    meta[name+'_distance']=int(s.at[name,'edge_distance'])
for k in [7,8]:
    cs = read('finemap/output.cred'+str(k),r'\s+',comment='#')
    keys = [c for c in cs if c.startswith('cred') and target in cs[c].values]
    assert len(keys)==1
    c=keys[0]
    v=cs.dropna(subset=[c]).set_index(c)
    s['FINEMAP_k'+str(k)+'_set_prob']=v[c.replace('cred','prob')]
credible=read('susie/credible_sets.tsv')
members=credible.loc[credible.credible_set.eq('L6'),'rsid']
s['SuSiE_L6_member']=s.index.isin(members)
m=s[s.SuSiE_L6_member|s.FINEMAP_k7_set_prob.notna()|s.FINEMAP_k8_set_prob.notna()]
save(m[cols+['r_to_'+target,'r_to_'+proxy,'FINEMAP_k7_set_prob','FINEMAP_k8_set_prob','SuSiE_L6_member']].sort_values('FINEMAP_k7_set_prob',ascending=False).reset_index(),'cs_members')
(up,down)=local.keys()
assert abs(anchor[target][down]-anchor[proxy][up])<1e-8
meta['anchor_pair_r']=float(anchor[target][down])
meta['target_z_cond_proxy']=float((z[up]-meta['anchor_pair_r']*z[down])/np.sqrt(1-meta['anchor_pair_r']**2))
meta['proxy_z_cond_target']=float((z[down]-meta['anchor_pair_r']*z[up])/np.sqrt(1-meta['anchor_pair_r']**2))
(out/'genetic_qc.json').write_text(json.dumps(meta,indent=2)+'\n')
