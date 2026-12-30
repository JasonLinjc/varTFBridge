"""Collect measured regional members and establish a fixed-target expanded domain."""
import json
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import norm
from prepare_v2 import B,R,OLD,TRAITS,sha

S=R/'summary';E=R/'evidence';S.mkdir(exist_ok=False);E.mkdir(exist_ok=False)
pieces=[];receipts=[];regions=[]
for trait in TRAITS:
    root=R/'traits_v2'/trait
    receipt=json.loads((root/'COMPLETE.json').read_text())
    assert sha(root/'accessible_measured_members.tsv.gz')==receipt['output_sha256']
    d=pd.read_csv(root/'accessible_measured_members.tsv.gz',sep='\t',low_memory=False)
    assert d.trait.eq(trait).all()
    pieces.append(d);receipts.append(receipt)
    regions.append(pd.read_csv(root/'frozen_regions.tsv',sep='\t'))
members=pd.concat(pieces,ignore_index=True)
assert not members.duplicated(['trait','locus_id','variant_key']).any()
members.to_csv(E/'all_eligible_regional_members.tsv.gz',sep='\t',index=False)
pd.concat(regions).to_csv(S/'frozen_regions.tsv',sep='\t',index=False)
old=pd.read_csv(OLD/'evidence/comparison_variants.tsv.gz',sep='\t')
oldmem=pd.read_csv(OLD/'evidence/original_memberships_preserved.tsv.gz',sep='\t')
target=set(old.loc[old.FP,'key']);oldkeys=set(old.key)
assert oldkeys<=set(members.variant_key),'Frozen comparison SNP missing; inspect rather than silently drop'
# Original PIP preservation is checked at full trait/locus/variant resolution.
check=oldmem[['trait','locus','key','pip']].drop_duplicates().merge(
    members[['trait','locus_id','variant_key','finemap_pip']],left_on=['trait','locus','key'],
    right_on=['trait','locus_id','variant_key'],how='left',validate='one_to_one')
assert check.finemap_pip.notna().all() and np.allclose(check.pip,check.finemap_pip,rtol=0,atol=1e-12)
fp=members.groupby('variant_key').expanded_raw_FP_overlap.agg(['min','max'])
assert fp['min'].eq(fp['max']).all()
assert fp.loc[list(target),'max'].all()
assert not fp.loc[list(oldkeys-target),'max'].any()
otherfp=set(fp.index[fp['max']])-target
eligible=set(fp.index[~fp['max']])|target
m=members[members.variant_key.isin(eligible)].copy()
for col in ['z','maf','finemap_pip']:m[col]=pd.to_numeric(m[col],errors='coerce')
m['neglog10p']=(-np.log(2)-norm.logsf(m.z.abs()))/np.log(10)
valid=m[['z','maf','finemap_pip']].notna().all(axis=1)&np.isfinite(m.z)&m.maf.gt(0)&m.maf.le(.5)
assert valid.all(),'Invalid GWAS covariate in eligible measured row'
x=m.groupby('variant_key').agg(GWAS_MAF_median=('maf','median'),GWAS_MAF_min=('maf','min'),GWAS_MAF_max=('maf','max'),
    membership_max_neglog10p=('neglog10p','max'),n_measured_trait_loci=('trait','size'),
    FINEMAP_PIP_min=('finemap_pip','min'),FINEMAP_PIP_max=('finemap_pip','max')).reset_index().rename(columns={'variant_key':'key'})
x['FP']=x.key.isin(target);x['in_previous_CS_domain']=x.key.isin(oldkeys)
parts=x.key.str.extract(r'^(\d+):(\d+):([ACGT])>([ACGT])$')
x['chrom_new']='chr'+parts[0];x['pos0_new']=parts[1].astype(int)-1;x['REF_new']=parts[2];x['ALT_new']=parts[3]
comp=str.maketrans('ACGT','TGCA')
x['mutation_class']=[f'{r}>{a}' if r in 'CT' else f'{r.translate(comp)}>{a.translate(comp)}' for r,a in zip(parts[2],parts[3])]
# Regional anchor unions are conservative exclusion proxies, not measured SNP-to-anchor LD.
anchor=B/'foodie210_gpn_alphagenome_20261106/evidence/CS_members_GPN_overlay.tsv.gz'
am=pd.read_csv(anchor,sep='\t',usecols=['trait','locus','LD_group'])
byregion=am.groupby(['trait','locus']).LD_group.agg(lambda v:set(v.dropna().astype(str)))
assert all((t,l) in byregion.index for t,l in m[['trait','locus_id']].drop_duplicates().itertuples(index=False,name=None))
groups={};loci={}
for r in m[['trait','locus_id','variant_key']].itertuples(index=False):
    groups.setdefault(r.variant_key,set()).update(byregion[(r.trait,r.locus_id)])
    loci.setdefault(r.variant_key,set()).add(r.trait+':'+r.locus_id)
x['LD_groups']=x.key.map(lambda k:';'.join(sorted(groups[k])))
x['regional_memberships']=x.key.map(lambda k:';'.join(sorted(loci[k])))
x['LD_anchor_scope']='union_of_original_anchors_in_measured_regions; conservative exclusion proxy'
x.to_csv(E/'seed.tsv.gz',sep='\t',index=False)
pd.DataFrame({'key':sorted(otherfp)}).to_csv(E/'additional_FP_not_controls.tsv.gz',sep='\t',index=False)
counts=pd.DataFrame([{'trait':r['trait'],'regions':r['region_n'],'eligible_members':r['eligible_member_n'],
    'unique_variants':r['unique_variants'],'FP_members':r['FP_members']} for r in receipts])
counts.to_csv(S/'trait_coverage.tsv',sep='\t',index=False)
report=dict(status='complete',frozen_trait_region_n=len(pd.concat(regions)),traits=TRAITS,
    original_comparison_n=len(old),original_target_n=len(target),eligible_member_n=len(members),
    all_accessible_unique_n=members.variant_key.nunique(),comparison_unique_n=len(x),
    nonFP_control_pool_n=int((~x.FP).sum()),new_nonFP_n=int((~x.FP&~x.in_previous_CS_domain).sum()),
    additional_FP_excluded_from_controls=len(otherfp),original_CS_PIPs_preserved=True,
    original_column_snapshot=str(OLD/'evidence/comparison_variants.tsv.gz'),original_snapshot_sha256=sha(OLD/'evidence/comparison_variants.tsv.gz'),
    PIP_policy='No low-PIP threshold; actual measured FINEMAP probabilities only; no imputation or GCTB substitution',
    comparison_policy='Fixed 142 targets. Paired expanded and CS branches use identical expanded-measurement covariates and regional exclusion proxies; frozen previous result remains separate.',
    preparation_receipts=receipts)
(S/'SEED_VALIDATION.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k!='preparation_receipts'},indent=2),flush=True)
