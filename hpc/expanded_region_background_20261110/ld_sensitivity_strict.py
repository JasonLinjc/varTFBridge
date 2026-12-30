"""Audit dependence and leave-chromosome balance of frozen exploratory matches."""
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

R = Path('/__vartfbridge__/work/varTFBridge/expanded_region_background_20261110/strict_ld')
assert json.loads((R/'summary/VALIDATION.json').read_text())['status']=='complete'
x=pd.read_csv(R/'evidence/comparison_variants.tsv.gz',sep='\t').set_index('key',drop=False)
p=pd.read_csv(R/'evidence/exploratory_matched_pairs.tsv.gz',sep='\t')
x['log_MAF']=np.log10(x.LD_MAF.where(x.LD_MAF.gt(0)))
x['log_DNase']=np.log1p(x.DNase_501_mean)
x['log_TSS']=np.log10(1+x.nearest_pc_TSS_distance)
x['log_association']=np.log1p(x.membership_max_neglog10p)
features=['log_MAF','GC_501','log_DNase','log_TSS','log_association']
parent={k:k for k in x.index}


def find(k):
    while parent[k]!=k:
        parent[k]=parent[parent[k]];k=parent[k]
    return k


def union(a,b):
    a,b=find(a),find(b)
    if a!=b:parent[b]=a


first={}
for key,r in x.iterrows():
    tokens=[]
    if pd.notna(r.LD_groups):tokens+=['anchor:'+s for s in str(r.LD_groups).split(';')]
    if pd.notna(r['unit_r2_0.1']):tokens+=['GW:'+str(r['unit_r2_0.1'])]
    for token in tokens:
        if token in first:union(key,first[token])
        else:first[token]=key
x['combined_LD_component']=[find(k) for k in x.index]
rows=[];loo=[];weights=[]
for domain,d in p.groupby('domain'):
    tw=d.groupby('target').weight.sum();cw=d.groupby('control').weight.sum()
    collision=sum(find(r.target)==find(r.control) for r in d.itertuples())
    for name,w in [('FP',tw),('nonFP',cw)]:
        q=x.loc[w.index];clusters=w.groupby(q.combined_LD_component).sum();chrom=w.groupby(q.chrom_new).sum()
        rows.append(dict(domain=domain,group=name,variants=len(w),weight_sum=w.sum(),
            SNP_ESS=w.sum()**2/(w**2).sum(),LD_component_n=len(clusters),
            LD_weight_ESS=clusters.sum()**2/(clusters**2).sum(),max_LD_weight_fraction=clusters.max()/clusters.sum(),
            max_chr_weight_fraction=chrom.max()/chrom.sum(),largest_chr=chrom.idxmax(),
            pair_transitive_LD_collision_count=collision,
            interpretation='conservative connected components of existing labels, not new LD measurement'))
        for key,weight in w.items():weights.append(dict(domain=domain,group=name,key=key,weight=weight,combined_LD_component=find(key),chrom=x.at[key,'chrom_new']))
    # Remove entire matched sets touching the chromosome; keep equal target/control total weight.
    for chrom in sorted(x.chrom_new.unique(),key=lambda c:int(c[3:])):
        affected=set(d.loc[d.target.map(x.chrom_new).eq(chrom)|d.control.map(x.chrom_new).eq(chrom),'target'])
        q=d[~d.target.isin(affected)]
        a=q.groupby('target').weight.sum();b=q.groupby('control').weight.sum()
        for col in features:
            va=x.loc[a.index,col].to_numpy(float);vb=x.loc[b.index,col].to_numpy(float)
            if len(va)>1 and len(vb)>1:
                ma=np.average(va,weights=a);mb=np.average(vb,weights=b)
                sd=np.sqrt((np.average((va-ma)**2,weights=a)+np.average((vb-mb)**2,weights=b))/2)
                smd=(ma-mb)/sd if sd else np.nan
            else:smd=np.nan
            loo.append(dict(domain=domain,excluded_chromosome=chrom,feature=col,remaining_targets=len(a),SMD=smd,
                sensitivity='remove matched sets touching chromosome; no rematching'))
pd.DataFrame(rows).to_csv(R/'summary/LD_weight_diagnostics.tsv',sep='\t',index=False)
pd.DataFrame(loo).to_csv(R/'summary/leave_chromosome_balance.tsv',sep='\t',index=False)
pd.DataFrame(weights).to_csv(R/'evidence/matched_LD_weights.tsv.gz',sep='\t',index=False)
(R/'summary/LD_VALIDATION.json').write_text(json.dumps(dict(status='complete',variant_n=len(x),combined_components=x.combined_LD_component.nunique(),
    pair_rows=len(p),new_pairwise_LD_computation=False,matching_modified=False,
    limitations='Approximate historical LD units; connected components may be broad; no independence or calibrated null claim'),indent=2)+'\n')
print(pd.DataFrame(rows).to_string(index=False),flush=True)
