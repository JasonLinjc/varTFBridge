"""Diagnostic leave-one-condition-out counts; never replace the frozen matches."""
import json
from pathlib import Path
import numpy as np
import pandas as pd

R=Path('/__vartfbridge__/work/varTFBridge/component_comparison_20261110')
x=pd.read_csv(R/'evidence/comparison_variants.tsv.gz',sep='\t').set_index('key',drop=False)
design=json.loads((R/'summary/MATCHING_DESIGN.json').read_text())
x['log_MAF']=np.log10(x.LD_MAF)
x['log_DNase']=np.log1p(x.DNase_501_mean)
x['log_TSS']=np.log10(1+x.nearest_pc_TSS_distance)
x['log_association']=np.log1p(x.membership_max_neglog10p)
rows=[]
for domain,z in [('all_DNase_SNV',x),('common_cached_AI',x[x.AI_available])]:
    a=z[z.FP];b=z[~z.FP]
    for r in a.itertuples():
        masks={'mutation_class':b.mutation_class.eq(r.mutation_class),
               'promoter_1kb':b.promoter_1kb.eq(r.promoter_1kb),
               'GW_LD':b['unit_r2_0.1'].ne(z.at[r.Index,'unit_r2_0.1']),
               'anchor_LD':~b.LD_groups.astype(str).map(lambda s:bool(set(str(r.LD_groups).split(';'))&set(s.split(';')))),
               'distance_1Mb':b.chrom_new.ne(r.chrom_new)|(b.pos0_new-r.pos0_new).abs().gt(1000000)}
        for col,limit in design['calipers'].items():masks[col]=(b[col]-z.at[r.Index,col]).abs().le(limit)
        for omit in ['none']+list(masks):
            mask=np.logical_and.reduce([m.to_numpy() for k,m in masks.items() if k!=omit])
            q=b[mask]
            rows.append(dict(domain=domain,target=r.key,omitted_condition=omit,control_SNP_n=len(q),
                control_GW_LD_n=q['unit_r2_0.1'].nunique()))
t=pd.DataFrame(rows)
t.to_csv(R/'evidence/eligibility_leave_one_condition.tsv.gz',sep='\t',index=False)
s=t.groupby(['domain','omitted_condition']).agg(targets=('target','size'),
    targets_with_any=('control_SNP_n',lambda v:int(v.gt(0).sum())),
    targets_with_3_SNP=('control_SNP_n',lambda v:int(v.ge(3).sum())),
    targets_with_3_GW_LD=('control_GW_LD_n',lambda v:int(v.ge(3).sum())),
    median_control_SNP=('control_SNP_n','median')).reset_index()
s.to_csv(R/'summary/eligibility_bottlenecks.tsv',sep='\t',index=False)
print(s.to_string(index=False))
