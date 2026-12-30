"""Read-only coverage audit of frozen comparison universes and transcript bridges."""
import hashlib,json,re
from pathlib import Path
import pandas as pd,numpy as np
B=Path('/__vartfbridge__/work/varTFBridge')
R=B/'manuscript_next_audit_20261109';OUT=R/'summary';OUT.mkdir(exist_ok=False)
G=B/'foodie210_gpn_alphagenome_20261106'
sources={}
def read(p,**kw):
 sources[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest()
 return pd.read_csv(p,sep='\t',**kw)
bg=read(G/'evidence/CS_background_GPN_DNase.tsv.gz',low_memory=False)
mem=read(G/'evidence/CS_members_GPN_overlay.tsv.gz',low_memory=False)
ai=read(G/'evidence/AlphaGenome_all_CS_and_candidates.tsv.gz',low_memory=False)
c=read(G/'final/all210_preserved_GPN_AlphaGenome.tsv',low_memory=False)
assert bg.key.is_unique and ai.variant_key.is_unique and c.variant_key.is_unique
assert mem.trait.nunique()==14 and len(c)==210
for x,col in [(bg,'qc'),(mem,'qc')]:assert x[col].astype(str).str.lower().eq('true').all()
x=bg.merge(ai,left_on='key',right_on='variant_key',how='left',validate='one_to_one')
x['is_SNV']=x.key.str.extract(r':([^:]+)$',expand=False).str.fullmatch('[ACGT]>[ACGT]')
x['cached_AG_available']=x[['AG_ATAC','AG_DNASE']].notna().all(axis=1)
x['GPN_all3']=x[[f'gpn_{k}_abs_llr_calibrated' for k in ['P','M','V']]].notna().all(axis=1)
x['FP']=x.comparison_group.eq('raw_FOODIE_FP_member')
for col in ['K562_DNase_union','K562_DNase_both']:
 assert x[col].isin([True,False]).all()
rows=[]
for domain,mask in [('all_basic_QC_multimember_CS',np.ones(len(x),bool)),('DNase_union',x.K562_DNase_union),('DNase_both',x.K562_DNase_both)]:
 for fp in [True,False]:
  z=x.loc[mask & x.FP.eq(fp)]
  for snvs in [False,True]:
   q=z[z.is_SNV] if snvs else z
   keys=set(q.key);m=mem[mem.key.isin(keys)]
   ld=set(g for item in q.LD_groups.dropna().astype(str) for g in item.split(';') if g not in ['','nan'])
   rows.append(dict(domain=domain,FP=fp,SNV_only=snvs,variants=len(q),memberships=len(m),traits=m.trait.nunique(),
    anchor_LD_groups=len(ld),GPN_all3=int(q.GPN_all3.sum()),cached_AG_both=int(q.cached_AG_available.sum()),
    cached_AG_fraction=float(q.cached_AG_available.mean()) if len(q) else None))
pd.DataFrame(rows).to_csv(OUT/'background_coverage.tsv',sep='\t',index=False)
# Same centered forward cached branch for both groups; no mixing with best-of-shifts.
primary=x[x.K562_DNase_union & x.is_SNV & x.cached_AG_available].copy()
assert primary.AG_checkpoint_sha256.nunique()==1 and primary.AG_context_bp.nunique()==1
assert set(primary.AG_orientation)=={'forward'}
state=[]
for fp,q in primary.groupby('FP'):
 for col in ['AG_ATAC','AG_DNASE']:
  state.append(dict(FP=bool(fp),track=col,n=len(q),median_abs_effect=q[col].abs().median(),
   p25_abs=q[col].abs().quantile(.25),p75_abs=q[col].abs().quantile(.75),
   nonzero_numeric=int(q[col].abs().gt(1e-5).sum()),caveat='descriptive ascertainment-biased subset; not efficacy or calibrated enrichment'))
pd.DataFrame(state).to_csv(OUT/'common_cached_domain_descriptive.tsv',sep='\t',index=False)
# Membership-preserving denominators by trait; never interpret deduplicated representative trait/PIP as all evidence.
m=mem.merge(x[['key','FP','K562_DNase_union','is_SNV','cached_AG_available']],on='key',validate='many_to_one')
rr=[]
for trait,z in m.groupby('trait'):
 rr.append(dict(trait=trait,memberships=len(z),variants=z.key.nunique(),CS=z[['locus','k','cs']].drop_duplicates().shape[0],
  DNase_union_variants=z[z.K562_DNase_union].key.nunique(),common_cached_SNV_variants=z[z.K562_DNase_union & z.is_SNV & z.cached_AG_available].key.nunique()))
pd.DataFrame(rr).to_csv(OUT/'trait_denominators.tsv',sep='\t',index=False)
# Candidate-only component flags: descriptive, no claim that non-FP lacks genes/TFs.
cc=c.merge(x[['key','K562_DNase_union','cached_AG_available']],left_on='variant_key',right_on='key',how='left',validate='one_to_one')
flags={
 'all210':np.ones(len(cc),bool),
 'scope_in_scope':cc.scope_state.eq('in_scope'),
 'AG_matched_TF_track_available':pd.to_numeric(cc.AG_motif_matched_track_n,errors='coerce').gt(0),
 'both_accessibility_numeric_direction_stable':cc.AG_ATAC_direction.isin(['gain','loss'])&cc.AG_DNASE_direction.isin(['gain','loss'])&(cc.AG_ATAC_direction==cc.AG_DNASE_direction),
 'DNase_union':cc.K562_DNase_union.fillna(False),
 'cached_center_AG_available':cc.cached_AG_available.fillna(False)}
pd.DataFrame([dict(flag=k,n=int(v.sum()),denominator=210) for k,v in flags.items()]).to_csv(OUT/'candidate_component_coverage.tsv',sep='\t',index=False)
# Raw quantification and current transcript IDs, independent of earlier gene-ID filter.
quantbase=B/'foodie_three_cell_20261020/resources_v2/prepared'
qa=[]
for rep in ['rep1','rep2']:
 q=read(quantbase/f'K562.{rep}.transcripts.tsv',low_memory=False)
 q=q[q.gene_name.isin(['HOMEZ','RNF212B'])].copy();q['rep']=rep;qa.append(q)
q=pd.concat(qa,ignore_index=True);q['stable']=q.transcript_id.str.split('.').str[0]
assert not q.duplicated(['stable','rep']).any()
gtf=Path('/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.annotation.gtf')
annotations=[]
for line in gtf.open():
 if line.startswith('#'):continue
 a=line.rstrip().split('\t')
 if a[2]!='transcript':continue
 attr=dict(re.findall(r'(\w+) "([^"]*)"',a[8]))
 if attr.get('gene_name') not in ['HOMEZ','RNF212B']:continue
 annotations.append(dict(gene_name=attr['gene_name'],current_gene_id=attr['gene_id'],current_transcript=attr['transcript_id'],stable=attr['transcript_id'].split('.')[0],chrom=a[0],strand=a[6],tss0=int(a[3])-1 if a[6]=='+' else int(a[4])-1))
ann=pd.DataFrame(annotations);assert ann.stable.is_unique
bridge=ann.merge(q,on=['stable','gene_name'],how='outer',validate='one_to_many')
bridge['gene_id_changed']=bridge.current_gene_id.str.split('.').str[0]!=bridge.gene_id.str.split('.').str[0]
bridge['status']=np.where(bridge.tpm.notna(),'quantified_stable_transcript_bridge','not_quantified_NA_not_zero')
bridge.to_csv(OUT/'HOMEZ_RNF212B_raw_quant_bridge.tsv',sep='\t',index=False)
q.groupby(['gene_name','rep']).agg(transcripts=('stable','nunique'),TPM=('tpm','sum'),nonzero=('tpm',lambda s:int((s>0).sum()))).reset_index().to_csv(OUT/'gene_expression_coverage.tsv',sep='\t',index=False)
# Diagnose the actual pre-existing filter; do not call missing old TSS a true biological absence.
links=read(B/'agent_chorus210_20261106/evidence/re2g_links.tsv.gz')
hg=set(links.loc[links.gene.eq('HOMEZ'),'gene_id'].str.split('.').str[0]);current=set(ann.loc[ann.gene_name.eq('HOMEZ'),'current_gene_id'].str.split('.').str[0])
validation=dict(status='complete',variants=len(bg),memberships=len(mem),traits=sorted(mem.trait.unique()),candidate_count=len(c),
 primary_common_cached_SNV_count=len(primary),shared_model_checkpoint=primary.AG_checkpoint_sha256.unique().tolist(),
 background_is_only_basic_QC_not_independent_region_stability=True,comparison_not_causal_negatives=True,
 HOMEZ_re2g_gene_ids=sorted(hg),HOMEZ_current_gene_ids=sorted(current),HOMEZ_gene_ID_filter_excludes_current=not bool(hg&current),
 missing_comparison_covariates=[k for k in ['MAF','GC','quantitative_DNase','CRE_type','TSS_distance','uniform_nonFP_CRE_gene_links','nonFP_matched_TF_predictions'] if k not in x.columns],
 source_hashes=sources,no_new_model_inference=True,original_QC_modified=False)
(OUT/'VALIDATION.json').write_text(json.dumps(validation,indent=2)+'\n')
print(json.dumps({k:v for k,v in validation.items() if k!='source_hashes'}))
