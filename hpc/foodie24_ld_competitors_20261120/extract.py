"""Inspect the original phenotype-specific fits and stream only LD anchor rows."""
import csv
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parent/'rs13066793_rs548069293_liver_followup_20261113'))
from helpers import chr_sequence

def read(p, space=False):
    with p.open() as f:
        if space:
            cols=next(f).split()
            return [dict(zip(cols,l.split())) for l in f if l.strip()]
        return list(csv.DictReader(f,delimiter='\t'))

def write(p, rows):
    with p.open('x') as f:
        w=csv.DictWriter(f, list(rows[0]), delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)

def run(row):
    d=Path(row['fit']); fm=d/'finemap'; su=d/'susie'
    master=next(csv.DictReader((fm/'master').open(),delimiter=';'))
    ldpath=Path(master['ld']);lddir=ldpath.parent
    ldinfo=json.loads((lddir/'ld.log').read_text())
    assert ldinfo['method']=='mean_imputed_centered_normalized_A1_dosage_Gram' and ldinfo['n']==24986
    ids=(lddir/'ld.snplist').read_text().splitlines()
    assert ids==(d/'ld.snplist').read_text().splitlines() and len(ids)==len(set(ids))==ldinfo['variants']
    s=read(d/'summary.tsv');q=read(lddir/'ld.variant_qc.tsv');z=read(Path(master['z']),True)
    assert all([r['rsid'] for r in table]==ids for table in (s,z,q))
    assert all(all(a[k]==b[k] for k in ('allele1','allele2','position')) for a,b in zip(s,z))
    frows=read(Path(master['snp']),True)
    pip={r['rsid']:float(r['prob']) for r in frows}
    assert set(pip)==set(ids) and all(ids[int(r['index'])-1]==r['rsid'] for r in frows)
    target=row['rsid']; lead=min(s,key=lambda x:(float(x['p']),-abs(float(x['z']))))['rsid']
    assert abs(pip[target]-float(row['finemap_pip']))<1e-6
    anchors={target,lead}
    index={v:i for i,v in enumerate(ids)}
    need={index[a] for a in anchors};ld={}
    with ldpath.open('rb') as f:
        for i,line in enumerate(f):
            if i in need:
                x=list(map(float,line.split()))
                assert len(x)==len(ids) and all(math.isfinite(y) and abs(y)<=1.000001 for y in x) and abs(x[i]-1)<1e-6
                ld[ids[i]]=x
                if len(ld)==len(anchors):break
    assert abs(ld[target][index[lead]]-ld[lead][index[target]])<1e-6
    model={};cs={}
    for path in fm.glob('output.cred*'):
        k=int(path.suffix[5:]);lines=path.read_text().splitlines()
        model[k]=float(lines[0].split()[-1])
        header=next(i for i,l in enumerate(lines) if l.startswith('index '))
        data=[l.split() for l in lines[header+1:] if l.strip()]
        for j in range(1,k+1):
            cs[k,j]={x[2*j-1] for x in data if x[2*j-1]!='NA'}
    best=max(model,key=model.get)
    scs=defaultdict(set);spip={}
    diag={r['metric']:r['value'] for r in read(su/'diagnostics.tsv')} if (su/'diagnostics.tsv').exists() else {}
    sus='missing' if not diag else 'nonconverged' if diag['converged'].upper()!='TRUE' else 'converged'
    if sus=='converged':
        sp=read(su/'pip.tsv')
        assert [r['rsid'] for r in sp]==ids and all(all(a[k]==b[k] for k in ('allele1','allele2','position')) for a,b in zip(s,sp))
        spip={r['rsid']:r['pip'] for r in sp}
        for r in read(su/'credible_sets.tsv'):scs[r['credible_set']].add(r['rsid'])
    def members(sets,anchor):
        return set().union(*(vs for vs in sets if anchor in vs))
    mc=[v for (k,j),v in cs.items() if k==best]
    m={a:members(mc,a) for a in anchors}; u={a:members(scs.values(),a) for a in anchors}
    near={a:{ids[i] for i,x in enumerate(ld[a]) if x*x>=.8} for a in anchors}
    comp={a:m[a]|u[a]|near[a] for a in anchors}
    var=[]
    for v in sorted(set.union(*comp.values()),key=index.get):
        i=index[v];r=s[i];a1,a2=r['allele1'],r['allele2'];chrom='chr'+r['chromosome'];pos=int(r['position'])
        ref=chr_sequence(chrom,pos-1,pos)
        ok={a1,a2}<=set('ACGT') and a1!=a2 and ref in (a1,a2)
        alt=(a2 if a1==ref else a1) if ok else ''
        if v==target:assert ref==row['ref'] and alt==row['alt']
        var.append(dict(i=row['i'],candidate=target,lead=lead,cell=row['cell'],trait=row['trait'],panels=row['panels'],rsid=v,
                key=f'{chrom}:{pos}:{ref}>{alt}' if ok else f'{chrom}:{pos}:{a1}/{a2}:unresolved',
                chrom=chrom,pos=pos,ref=ref,alt=alt,A1=a1,A2=a2,p=r['p'],beta_A1=r['beta'],seq_QC=ok,
                af_diff=abs(float(r['effect_allele_frequency'])-float(q[i]['ld_a1_frequency'])),ld_mac=round(49972*(1-float(q[i]['missing_rate']))*min(float(q[i]['ld_a1_frequency']),1-float(q[i]['ld_a1_frequency']))),
                r_target=ld[target][i],r2_target=ld[target][i]**2,r_lead=ld[lead][i],r2_lead=ld[lead][i]**2,
                in_target_FM_CS=v in m[target],in_target_SuSiE_CS=v in u[target] if sus=='converged' else '',
                in_lead_FM_CS=v in m[lead],in_lead_SuSiE_CS=v in u[lead] if sus=='converged' else '',
                target_comparison=v in comp[target],lead_comparison=v in comp[lead],
                FINEMAP_PIP=pip[v],SuSiE_PIP=spip.get(v,''),FINEMAP_CS=';'.join(str(j) for (k,j),vs in cs.items() if k==best and v in vs),
                SuSiE_CS=';'.join(j for j,vs in scs.items() if v in vs)))
    write(D/f"members_{row['i']}.tsv",var)
    (D/f"qc_{row['i']}.json").write_text(json.dumps(dict(**row,lead=lead,ld=str(ldpath),LD=ldinfo,susie_status=sus,diagnostics=diag,MAP_k=best,model_posteriors=model,
        target_MAP_CS_n=len(m[target]),target_SuSiE_CS_n=len(u[target]) if sus=='converged' else None,target_other_proxies=len(near[target])-1,
        lead_other_proxies=len(near[lead])-1,region_scope=len(ids),anchor_r2=ld[target][index[lead]]**2,
        alt_target_sets={k:sorted(members([vs for (kk,_),vs in cs.items() if kk==k],target)) for k in model}),indent=2))
if __name__=='__main__':run(read(D/'manifest.tsv')[int(sys.argv[1])])
