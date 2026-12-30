"""Descriptive LD-balanced GPN comparison; no enrichment significance claim."""
import json
import numpy as np
import pandas as pd
from integrate import ROOT as R
bg=pd.read_csv(R/'evidence/CS_members_GPN_overlay.tsv.gz',sep='\t',dtype={'LD_group':str})
c=pd.read_csv(R/'small/all210_GPN_overlay.tsv',sep='\t')
fp=set(bg.loc[bg.fp.notna(),'key'])
background=bg.loc[~bg.key.isin(fp)].drop_duplicates(['key','LD_group'])
groups=bg.groupby('key').LD_group.agg(set).to_dict()
rows=[]
for m in ['P','M','V']:
    col=f'gpn_{m}_abs_llr_calibrated'
    d=background[background[col].notna()].copy()
    d['weight']=1/d.groupby('LD_group')['key'].transform('size')
    vals=d[col].to_numpy();w=d.weight.to_numpy();ld=d.LD_group.to_numpy()
    for row in c.to_dict('records'):
        own=groups.get(row['variant_key'],set());keep=~np.isin(ld,list(own));v=row[col]
        percentile=np.nan if pd.isna(v) else float(np.sum(w[keep]*((vals[keep]<v)+0.5*(vals[keep]==v)))/w[keep].sum())
        rows.append(dict(variant_key=row['variant_key'],rsid=row['rsid'],model=m,own_LD_groups=';'.join(sorted(own)),background_groups=int(d.loc[keep,'LD_group'].nunique()),background_unique_variants=int(d.loc[keep,'key'].nunique()),LD_balanced_leave_own_group_out_percentile=percentile,interpretation='descriptive_equal_anchor_LD_weight_not_matched_null_or_pvalue'))
pd.DataFrame(rows).to_csv(R/'small/GPN_LD_sensitivity.tsv',sep='\t',index=False)
print('LD sensitivity complete',len(rows))
