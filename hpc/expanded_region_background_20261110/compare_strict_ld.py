"""Fixed-design paired CS and expanded-background diagnostics."""
import json
from collections import Counter
from pathlib import Path
import pandas as pd
import numpy as np
from prepare_v2 import B,R,OLD,sha
INPUT=R/'evidence';S=R/'strict_ld/summary';E=R/'strict_ld/evidence'
S.mkdir(parents=True,exist_ok=False);E.mkdir(parents=True,exist_ok=False)
x=pd.read_csv(INPUT/'comparison_variants_noAI.tsv.gz',sep='\t')
a=pd.read_csv(INPUT/'existing_cached_AI.tsv.gz',sep='\t')
assert x.key.is_unique and a.key.is_unique
x=x.merge(a,on='key',how='left',validate='one_to_one')
x['AI_available']=x[['AG_ATAC','AG_DNASE']].notna().all(axis=1)
assert x.FP.sum()==142 and (x.FP&x.AI_available).sum()==115

parent={k:k for k in x.key}
def find(k):
    while parent[k]!=k:
        parent[k]=parent[parent[k]];k=parent[k]
    return k
first={}
for row in x.itertuples():
    tokens=['anchor:'+a for a in str(row.LD_groups).split(';')]
    unit=x.at[row.Index,'unit_r2_0.1']
    if pd.notna(unit):tokens.append('GW:'+str(unit))
    for token in tokens:
        if token in first:
            a,b=find(row.key),find(first[token])
            if a!=b:parent[b]=a
        else:first[token]=row.key
x['joint_LD_component']=[find(k) for k in x.key]

x.to_csv(E/'comparison_variants.tsv.gz',sep='\t',index=False)
def write(df,name,small=False):
    df.to_csv((S if small else E)/name,sep='\t',index=False)
x['log_MAF']=np.log10(x.LD_MAF.where(x.LD_MAF.gt(0)))
x['log_DNase']=np.log1p(x.DNase_501_mean)
x['log_TSS']=np.log10(1+x.nearest_pc_TSS_distance)
x['log_association']=np.log1p(x.membership_max_neglog10p)
features=['log_MAF','GC_501','log_DNase','log_TSS','log_association']
features_all=features+['GC_101','GWAS_MAF_median','promoter_1kb','re2g_genes']


def describe(a,b,label,wa=None,wb=None):
    result=[]
    for col in features_all:
        va=a[col].astype(float).to_numpy();vb=b[col].astype(float).to_numpy()
        ia=np.isfinite(va);ib=np.isfinite(vb)
        aa=va[ia];bb=vb[ib]
        w1=np.ones(len(a)) if wa is None else np.asarray(wa);w2=np.ones(len(b)) if wb is None else np.asarray(wb)
        if len(aa) and len(bb):
            ma=np.average(aa,weights=w1[ia]);mb=np.average(bb,weights=w2[ib])
            v1=np.average((aa-ma)**2,weights=w1[ia]);v2=np.average((bb-mb)**2,weights=w2[ib]);sd=np.sqrt((v1+v2)/2)
            smd=(ma-mb)/sd if sd else (0 if ma==mb else np.nan)
        else:ma=mb=smd=np.nan
        result.append(dict(comparison=label,feature=col,n_a=len(a),n_b=len(b),measured_a=len(aa),measured_b=len(bb),mean_a=ma,mean_b=mb,SMD=smd))
    return result


diagnostics=describe(x[x.FP],x[~x.FP],'FP_vs_nonFP_all_DNase_SNV')
for fp in (True,False):
    z=x[x.FP.eq(fp)]
    diagnostics+=describe(z[z.AI_available],z[~z.AI_available],f'AI_available_vs_missing_FP_{fp}')
coverage=[]
for fp,z in x.groupby('FP'):
    for col in features_all+['unit_r2_0.1','unit_r2_0.2','LD_groups']:
        coverage.append(dict(FP=bool(fp),field=col,n=len(z),measured=int(z[col].notna().sum())))
write(pd.DataFrame(coverage),'covariate_coverage.tsv',True)
write(x.groupby(['FP','AI_available']).agg(variants=('key','size'),linked_variants=('re2g_genes',lambda z:int(z.gt(0).sum())),
    median_gene_count=('re2g_genes','median')).reset_index(),'domain_summary.tsv',True)

# Frozen exploratory calipers. No relaxation in response to observed balance.
calipers={'log_MAF':0.3,'GC_501':0.05,'log_DNase':0.5,'log_TSS':0.5,'log_association':0.5}
design=dict(calipers=calipers,controls_per_target=3,max_reuse_per_control_SNP=5,
    exact=['mutation_class','promoter_1kb'],exclude_shared_anchor_LD=True,exclude_shared_GW_r2_01=True,
    same_chromosome_min_distance_bp=1000000,one_control_per_GW_unit_per_target=True,
    diagnostic_gate_target_retention=0.8,diagnostic_gate_max_abs_SMD=0.1,
    interpretation='exploratory feasibility; gates do not establish exchangeability; no AI outcomes used for matching')
matches=[];readiness=[];targetrows=[]
reference_scales=x.loc[x.in_previous_CS_domain,features].std().replace(0,1)
for domain,sub in [('CS_paired',x[x.in_previous_CS_domain]),('expanded',x),('CS_paired_cached',x[x.in_previous_CS_domain & x.AI_available]),('expanded_cached',x[x.AI_available])]:
    complete=sub[features].notna().all(axis=1)&sub['unit_r2_0.1'].notna()&sub.LD_groups.notna()
    q=sub[complete].copy();a=q[q.FP];b=q[~q.FP]
    scales=reference_scales
    eligible={}
    for r in a.itertuples():
        ok=b.mutation_class.eq(r.mutation_class)&b.promoter_1kb.eq(r.promoter_1kb)&b['unit_r2_0.1'].ne(q.at[r.Index,'unit_r2_0.1'])
        ok &= b.joint_LD_component.ne(q.at[r.Index,'joint_LD_component'])
        anchors=set(str(r.LD_groups).split(';'))
        ok &= ~b.LD_groups.astype(str).map(lambda s:bool(anchors&set(s.split(';'))))
        ok &= b.chrom_new.ne(r.chrom_new)|(b.pos0_new-r.pos0_new).abs().gt(1000000)
        for col,limit in calipers.items():ok &= (b[col]-q.at[r.Index,col]).abs().le(limit)
        z=b[ok];distance=(((z[features]-q.loc[r.Index,features])/scales)**2).sum(axis=1)
        eligible[r.Index]=distance.sort_values(kind='stable').index.tolist()
    reuse=Counter();chosen=[]
    for idx in sorted(eligible,key=lambda i:(len(eligible[i]),q.at[i,'key'])):
        picks=[];lds=set()
        for j in eligible[idx]:
            unit=q.at[j,'joint_LD_component']
            if reuse[j]<5 and unit not in lds:picks.append(j);lds.add(unit)
            if len(picks)==3:break
        accepted=len(picks)==3
        targetrows.append(dict(domain=domain,target=q.at[idx,'key'],eligible_controls=len(eligible[idx]),retained=accepted))
        if accepted:
            for j in picks:
                reuse[j]+=1;chosen.append((idx,j));matches.append(dict(domain=domain,target=q.at[idx,'key'],control=q.at[j,'key'],weight=1/3))
    if chosen:
        targets=sorted(set(i for i,j in chosen));counts=Counter(j for i,j in chosen)
        da=q.loc[targets];db=q.loc[list(counts)];wb=np.array(list(counts.values()))/3
        diag=describe(da,db,domain+'_matched',wb=wb);diagnostics+=diag
        maxsmd=max(abs(r['SMD']) for r in diag if r['feature'] in features)
        retention=len(da)/int(sub.FP.sum())
        readiness.append(dict(domain=domain,total_FP=int(sub.FP.sum()),complete_FP=len(a),retained_FP=len(da),
            unique_controls=len(db),control_ESS=float(wb.sum()**2/(wb**2).sum()),max_SNP_reuse=max(counts.values()),
            retained_fraction=retention,max_abs_SMD=maxsmd,diagnostic_gate_pass=retention>=.8 and maxsmd<=.1,
            target_GW_LD_groups=da['unit_r2_0.1'].nunique(),control_GW_LD_groups=db['unit_r2_0.1'].nunique()))
    else:readiness.append(dict(domain=domain,total_FP=int(sub.FP.sum()),complete_FP=len(a),retained_FP=0,diagnostic_gate_pass=False))
write(pd.DataFrame(matches),'exploratory_matched_pairs.tsv.gz')
write(pd.DataFrame(targetrows),'matching_target_diagnostics.tsv',True)
write(pd.DataFrame(readiness),'matching_readiness.tsv',True)
write(pd.DataFrame(diagnostics),'balance_and_AI_missingness.tsv',True)
(S/'MATCHING_DESIGN.json').write_text(json.dumps(design,indent=2)+'\n')

previous=pd.read_csv(OLD/'summary/matching_readiness.tsv',sep='\t')
previous.to_csv(S/'previous_frozen_matching_readiness.tsv',sep='\t',index=False)
validation=dict(status='complete',variants=len(x),fixed_targets=int(x.FP.sum()),nonFP_controls=int((~x.FP).sum()),
    previous_CS_domain=int(x.in_previous_CS_domain.sum()),expanded_AI_controls=int((~x.FP&x.AI_available).sum()),
    original_results_unchanged=True,new_AI_inference=False,missing_PIP_imputed=False,
    matched_design='strict connected-component exclusion and distinct control components; original calipers/reuse/3 controls; paired branches share CS-derived distance scales and expanded genetic covariates; regional anchor unions are conservative exclusion proxies',
    outputs={str(p.relative_to(R)):sha(p) for folder in [E,S] for p in folder.iterdir() if p.is_file()})
(S/'VALIDATION.json').write_text(json.dumps(validation,indent=2)+'\n')
print(pd.DataFrame(readiness).to_string(index=False),flush=True)
