"""Frozen-domain annotation and exploratory matching; no AI inference or QC edits."""
import hashlib
import json
import re
from collections import defaultdict, Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
from pyfaidx import Fasta
from scipy.stats import norm

B = Path('/__vartfbridge__/work/varTFBridge')
R = B / 'component_comparison_20261110'
G = B / 'foodie210_gpn_alphagenome_20261106'
S = R / 'summary'
E = R / 'evidence'
S.mkdir(exist_ok=False)
E.mkdir(exist_ok=False)
sources = {}


def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for v in iter(lambda: f.read(8*1024*1024), b''):
            h.update(v)
    return h.hexdigest()


def track(p):
    p = Path(p)
    sources[str(p)] = dict(sha256=sha(p), bytes=p.stat().st_size)
    return p


def read(p, **kwargs):
    return pd.read_csv(track(p), sep='\t', low_memory=False, **kwargs)


def write(df, name, small=False):
    df.to_csv((S if small else E)/name, sep='\t', index=False)


bg = read(G/'evidence/CS_background_GPN_DNase.tsv.gz')
mem = read(G/'evidence/CS_members_GPN_overlay.tsv.gz')
ai = read(G/'evidence/AlphaGenome_all_CS_and_candidates.tsv.gz')
snv = bg.key.str.fullmatch(r'\d+:\d+:[ACGT]>[ACGT]')
x = bg.loc[bg.K562_DNase_union & snv].copy()
assert x.key.is_unique and len(x) == 3642
x['FP'] = x.comparison_group.eq('raw_FOODIE_FP_member')
assert x.FP.sum() == 142
x = x.merge(ai, left_on='key', right_on='variant_key', how='left', validate='one_to_one')
x['AI_available'] = x[['AG_ATAC', 'AG_DNASE']].notna().all(axis=1)
parts = x.key.str.extract(r'^(\d+):(\d+):([ACGT])>([ACGT])$')
x['chrom_new'] = 'chr' + parts[0]
x['pos0_new'] = parts[1].astype(int)-1
x['REF_new'], x['ALT_new'] = parts[2], parts[3]
complement = str.maketrans('ACGT', 'TGCA')
x['mutation_class'] = [f'{r}>{a}' if r in 'CT' else f'{r.translate(complement)}>{a.translate(complement)}' for r,a in zip(parts[2],parts[3])]
keys = set(x.key)
membership = mem[mem.key.isin(keys)].copy()
assert membership.trait.nunique() == 14
write(membership, 'original_memberships_preserved.tsv.gz')
print('domain',len(x),len(membership),flush=True)

# Actual LD-panel frequencies and independently prepared LD units; exact allele keys.
freq, units = [], []
for chrom in range(1,23):
    root = B/'foodie_genomewide_background_20261021'
    v = read(root/f'prepared/chr{chrom}/variants.tsv.gz')
    freq.append(v.loc[v.variant_key.isin(keys), ['variant_key','ld_a1_frequency_actual','missing_rate','mac_actual']])
    u = read(root/f'ld/chr{chrom}/variant_units.tsv.gz')
    units.append(u.loc[u.variant_key.isin(keys), ['variant_key','unit_r2_0.1','unit_r2_0.2']])
f = pd.concat(freq); u = pd.concat(units)
assert f.variant_key.is_unique and u.variant_key.is_unique
# AI variant_key is missing for unscored variants: use the genetic key for every join.
for table in (f,u):
    x = x.merge(table.rename(columns={'variant_key':'key'}), on='key', how='left', validate='one_to_one')
x['LD_MAF'] = np.minimum(x.ld_a1_frequency_actual, 1-x.ld_a1_frequency_actual)

# Native genetic input per actual fine-mapped locus, retaining trait membership.
audit = read(B/'foodie_erythroid14_projection_20261022/input_audit/locus_artifact_qc.tsv')
lookup = {(r.trait,r.locus_id):r.source_path for r in audit.itertuples()}
gw, missing = [], []
for (trait,locus), m in membership.groupby(['trait','locus']):
    path = Path(lookup[(trait,locus)])/'summary.tsv'
    if not path.is_file():
        missing.append(dict(trait=trait,locus=locus,path=str(path),reason='summary.tsv absent'))
        continue
    d = read(path)
    d = d[d.rsid.isin(m.rsid)].copy()
    selected = m[['key','rsid']].drop_duplicates()
    assert selected.rsid.is_unique and d.rsid.is_unique
    d = selected.merge(d,on='rsid',how='left',validate='one_to_one')
    for row in d.itertuples():
        c,p,alleles = row.key.split(':'); ref,alt = alleles.split('>')
        valid = pd.notna(row.position) and int(row.position)==int(p) and int(row.chromosome)==int(c) and {row.allele1,row.allele2}=={ref,alt}
        gw.append(dict(key=row.key,trait=trait,locus=locus,source_path=str(path),allele_position_match=valid,
            gwas_maf=row.maf if valid else np.nan,
            neglog10p=(-np.log(2)-norm.logsf(abs(row.z)))/np.log(10) if valid and pd.notna(row.z) else np.nan))
gw = pd.DataFrame(gw); write(gw,'trait_locus_GWAS_covariates.tsv.gz')
write(pd.DataFrame(missing,columns=['trait','locus','path','reason']),'missing_GWAS_sources.tsv',True)
g = gw.groupby('key').agg(GWAS_MAF_median=('gwas_maf','median'),GWAS_MAF_min=('gwas_maf','min'),GWAS_MAF_max=('gwas_maf','max'),
    membership_max_neglog10p=('neglog10p','max'),n_measured_trait_loci=('neglog10p','count')).reset_index()
x = x.merge(g,on='key',how='left',validate='one_to_one')
print('genetic annotations',len(gw),'missing loci',len(missing),flush=True)

# Reference and quantitative accessibility in fixed 101/501 bp windows.
fa_path = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')
fa = Fasta(str(fa_path), as_raw=True, sequence_always_upper=True, rebuild=False)
track(str(fa_path)+'.fai')
sources[str(fa_path)] = dict(bytes=fa_path.stat().st_size,mtime_ns=fa_path.stat().st_mtime_ns,verification='indexed_reference; all focal REF bases checked; full FASTA not rehashed')
receipt_path = B/'mch_dnase_exchangeability_20261102/resources/signal_receipt.json'
receipt = json.loads(track(receipt_path).read_text())
bws = []
for rec in receipt['files']:
    p = track(rec['path']); assert sources[str(p)]['sha256']==rec['sha256']
    assert rec['assembly']=='GRCh38' and rec['biosample']=='K562'
    bws.append((rec['accession'],pyBigWig.open(str(p))))
seqrows=[]
for r in x.itertuples():
    row={'key':r.key};pos=r.pos0_new;chrom=r.chrom_new
    assert fa[chrom][pos:pos+1] == r.REF_new
    for width in (101,501):
        start,end=pos-width//2,pos+width//2+1
        seq=fa[chrom][start:end]
        row[f'GC_{width}']=(seq.count('C')+seq.count('G'))/width if len(seq)==width and not set(seq)-set('ACGT') else np.nan
        for acc,bw in bws:
            v=np.asarray(bw.values(chrom,start,end));finite=np.isfinite(v)
            row[f'{acc}_{width}_coverage']=finite.mean()
            # Missing bigWig bases remain missing; never silently imputed to zero.
            row[f'{acc}_{width}_mean']=float(v.mean()) if finite.all() else np.nan
    seqrows.append(row)
for _,bw in bws:bw.close()
fa.close()
x=x.merge(pd.DataFrame(seqrows),on='key',validate='one_to_one')
for width in (101,501):
    cols=[f'{acc}_{width}_mean' for acc,_ in bws]
    x[f'DNase_{width}_mean']=x[cols].mean(axis=1).where(x[cols].notna().all(axis=1))

# Current protein-coding TSS proximity independent of rE2G/FOODIE selection.
gtf=track('/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.annotation.gtf')
tss=defaultdict(set)
with gtf.open() as handle:
    for line in handle:
        if line.startswith('#'):continue
        a=line.rstrip().split('\t')
        if a[2]!='transcript':continue
        attr=dict(re.findall(r'(\w+) "([^"]*)"',a[8]))
        if attr.get('gene_type')=='protein_coding':
            tss[a[0]].add(int(a[3])-1 if a[6]=='+' else int(a[4])-1)
tss={c:np.array(sorted(v)) for c,v in tss.items()}
dist=[]
for r in x.itertuples():
    v=tss[r.chrom_new];i=np.searchsorted(v,r.pos0_new)
    dist.append(min(abs(int(v[j])-r.pos0_new) for j in (i-1,i) if 0<=j<len(v)))
x['nearest_pc_TSS_distance']=dist
x['promoter_1kb']=x.nearest_pc_TSS_distance.le(1000)

# Uniform direct SNP overlap with all released DNase-only thresholded edges.
meta=json.loads(track(B/'agent_ai_cre_test_20261106/evidence/re2g_metadata.json').read_text())
assert meta['assembly']=='GRCh38' and meta['status']=='released' and any('DNaseOnly' in a for a in meta['aliases'])
path=B/'foodie_three_cell_20261020/resources_v2/input/ENCFF976OKL.bed.gz'
assert hashlib.md5(path.read_bytes()).hexdigest()==meta['md5sum']
links=read(path);n_raw=len(links);links=links.drop_duplicates()
index=defaultdict(list)
for i,r in links.iterrows():
    for binid in range(int(r.start)//1000,(int(r.end)-1)//1000+1): index[(r['#chr'],binid)].append(i)
edge_rows=[];annotations=[]
for r in x.itertuples():
    ids=[i for i in index[(r.chrom_new,r.pos0_new//1000)] if links.at[i,'start']<=r.pos0_new<links.at[i,'end']]
    z=links.loc[ids]
    annotations.append(dict(key=r.key,re2g_edges=len(z),re2g_genes=z.TargetGeneEnsemblID.nunique(),
        re2g_classes=';'.join(sorted(set(z['class']))),re2g_elements=z['name'].nunique(),
        re2g_status='released_links_overlap' if len(z) else 'no_direct_overlap_in_thresholded_release_not_no_gene'))
    for i in ids:edge_rows.append(dict(key=r.key,direct_variant_overlap=True,**links.loc[i].to_dict()))
write(pd.DataFrame(edge_rows),'uniform_direct_DNaseOnly_rE2G_edges.tsv.gz')
x=x.merge(pd.DataFrame(annotations),on='key',validate='one_to_one')

# Preserve the original columns, including representative PIP and all LD memberships.
orig=bg.set_index('key',drop=False).loc[x.key]
for col in bg.columns:
    a=orig[col].reset_index(drop=True);b=x[col].reset_index(drop=True)
    assert a.equals(b),col
write(x,'comparison_variants.tsv.gz')

# Coverage/missingness and standardized differences are diagnostics, not significance.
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
for domain,sub in [('all_DNase_SNV',x),('common_cached_AI',x[x.AI_available])]:
    complete=sub[features].notna().all(axis=1)&sub['unit_r2_0.1'].notna()&sub.LD_groups.notna()
    q=sub[complete].copy();a=q[q.FP];b=q[~q.FP]
    scales=q[features].std().replace(0,1)
    eligible={}
    for r in a.itertuples():
        ok=b.mutation_class.eq(r.mutation_class)&b.promoter_1kb.eq(r.promoter_1kb)&b['unit_r2_0.1'].ne(q.at[r.Index,'unit_r2_0.1'])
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
            unit=q.at[j,'unit_r2_0.1']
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
(S/'SOURCE_MANIFEST.json').write_text(json.dumps(sources,indent=2)+'\n')
validation=dict(status='complete',variant_n=len(x),FP_n=int(x.FP.sum()),nonFP_n=int((~x.FP).sum()),
    membership_n=len(membership),traits=sorted(membership.trait.unique()),AI_FP_n=int((x.FP&x.AI_available).sum()),
    AI_nonFP_n=int((~x.FP&x.AI_available).sum()),original_columns_preserved=True,original_QC_modified=False,
    re2g_source_raw_rows=n_raw,re2g_source_unique_rows=len(links),direct_edge_rows=len(edge_rows),
    all_REF_bases_match=True,LD_MAF_measured=int(x.LD_MAF.notna().sum()),GWAS_covariate_rows=len(gw),
    missing_GWAS_loci=len(missing),new_model_inference=False,matching_is_not_performance_validation=True,
    GWAS_strength_scope='maximum over represented credible-set trait/locus memberships, not all 14 full GWAS',
    LD_scope='historical anchor groups plus approximate genome-wide units; no new pairwise LD computation',
    outputs={str(p.relative_to(R)):sha(p) for d in (E,S) for p in d.iterdir() if p.is_file()})
(S/'VALIDATION.json').write_text(json.dumps(validation,indent=2)+'\n')
print(json.dumps({k:v for k,v in validation.items() if k!='outputs'},indent=2),flush=True)
