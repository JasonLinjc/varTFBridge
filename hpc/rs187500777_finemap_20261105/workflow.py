"""Audit frozen LD/GWAS representations, then run unfiltered cap sensitivity."""
import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import sensitivity_core as core

BASE = Path('/__vartfbridge__/work')
REF = Path('/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr10_GEL')
TARGET = 'rs187500777'
TRAITS = ['RC', 'RP', 'MCV']
LOCUS = {'RC': 'RCclump_chr10_68075888_70042975',
         'RP': 'RPclump_chr10_67764835_70042975',
         'MCV': 'MCVclump_chr10_68255852_70042975'}
RAW = {t: BASE/'erythroid14_regenie_gwfm_hg38_20260915/source'/
       f'{t}.site_all_site_all_var_result.2025-08-06.txt' for t in TRAITS}


def source(trait):
    return BASE/'erythroid14_regenie_clump_finemap_hg38_20260919/traits'/trait/'loci'/LOCUS[trait]


def save(path, value):
    def cast(x):
        if isinstance(x, np.generic):
            return x.item()
        raise TypeError(str(type(x)))
    path.write_text(json.dumps(value, default=cast, indent=2, allow_nan=False)+'\n')


def audit(root, trait):
    d = root/trait; d.mkdir(exist_ok=False)
    out = d/'audit'; out.mkdir()
    src = source(trait)
    z = pd.read_csv(src/'finemap/input.z',sep=r'\s+').set_index('rsid',drop=False)
    s = pd.read_csv(src/'summary.tsv',sep='\t').set_index('rsid',drop=False)
    names = (src/'ld.snplist').read_text().splitlines()
    assert list(z.index)==list(s.index)==names and z.index.is_unique and TARGET in z.index
    assert np.isfinite(z[['beta','se','maf']].to_numpy()).all() and z.se.gt(0).all()
    assert (z[['allele1','allele2','position']].to_numpy()==s[['allele1','allele2','position']].to_numpy()).all()
    assert np.allclose(z.beta,z.se*s.z,rtol=1e-9,atol=1e-12)
    assert np.allclose(z.se,s.se,rtol=0,atol=1e-12)
    assert np.allclose(z.maf,s.maf,rtol=0,atol=1e-12)
    # Reconcile every retained SNP to raw REGENIE statistics, allowing only
    # the explicitly accounted A1/A2 orientation swap.
    lookup={(int(r.position),*sorted([r.allele1,r.allele2])):r.rsid for r in s.itertuples()}
    assert len(lookup)==len(s)
    raw_stat = RAW[trait].stat()
    rawparts=[]
    cols=['CHROM','GENPOS','ID','ALLELE0','ALLELE1','A1FREQ','INFO','N','TEST','BETA','SE','MAC']
    for chunk in pd.read_csv(RAW[trait],sep='\t',dtype=str,usecols=cols,chunksize=200000):
        part=chunk.loc[chunk.CHROM.eq('10')].copy()
        part=part.loc[pd.to_numeric(part.GENPOS).between(s.position.min(),s.position.max())]
        if part.empty:continue
        part['rsid']=[lookup.get((int(p),*sorted([a.upper(),b.upper()])), '') for p,a,b in zip(part.GENPOS,part.ALLELE0,part.ALLELE1)]
        rawparts.append(part[part.rsid.ne('') & part.TEST.eq('ADD')])
    raw=pd.concat(rawparts).set_index('rsid',drop=False)
    assert raw.index.is_unique and set(raw.index)==set(s.index)
    raw=raw.loc[s.index]
    same=raw.ALLELE1.str.upper().to_numpy()==s.allele1.to_numpy()
    beta=np.where(same,raw.BETA.astype(float),-raw.BETA.astype(float))
    af=np.where(same,raw.A1FREQ.astype(float),1-raw.A1FREQ.astype(float))
    assert np.allclose(beta,s.beta,rtol=1e-10,atol=1e-12)
    assert np.allclose(af,s.effect_allele_frequency,rtol=0,atol=1e-12)
    assert np.allclose(raw.SE.astype(float),s.se,rtol=1e-10,atol=1e-12)
    assert np.array_equal(raw.N.astype(int),s.n)
    assert np.allclose(raw.INFO.astype(float),s['info'],rtol=0,atol=1e-12)
    raw_hash=core.digest(RAW[trait])
    assert (RAW[trait].stat().st_size, RAW[trait].stat().st_mtime_ns)==(raw_stat.st_size, raw_stat.st_mtime_ns)
    print(trait,'RAW_GWAS_VERIFIED',len(s),flush=True)
    # Select diagnostic submatrix before inspecting agreement. Full region
    # frequency/MAC is decoded; no participant-level output is persisted.
    configs=pd.read_csv(src/'finemap/output.config',sep=r'\s+',nrows=10)
    selected={TARGET}|set(s.z.abs().nlargest(100).index)
    for c in configs['config']:selected.update(c.split(','))
    rng=np.random.default_rng(20261105)
    for mask in [s.ld_minor_allele_count.lt(20),s.ld_minor_allele_count.ge(20)&s.maf.lt(.01),s.maf.ge(.01)]:
        pool=s.index[mask];selected.update(rng.choice(pool,min(100,len(pool)),replace=False))
    ids=[rs for rs in s.index if rs in selected]
    idx={rs:i for i,rs in enumerate(ids)}
    offsets={}
    with Path(str(REF)+'.bim').open() as f:
        for i,line in enumerate(f):
            a=line.split()
            if a[1] in s.index:
                assert a[1] not in offsets;offsets[a[1]]=(i,a)
    assert set(offsets)==set(s.index)
    with Path(str(REF)+'.fam').open() as f:nref=sum(1 for _ in f)
    assert nref==24986
    width=(nref+3)//4;matrix=np.empty((len(ids),nref));freq=[]
    with Path(str(REF)+'.bed').open('rb') as f:
        assert f.read(3)==b'\x6c\x1b\x01'
        for rs,row in s.iterrows():
            j,a=offsets[rs];assert int(a[3])==row.position and a[4:6]==[row.allele1,row.allele2]
            f.seek(3+j*width);packed=np.frombuffer(f.read(width),dtype=np.uint8)
            codes=((packed[:,None]>>np.array([0,2,4,6],dtype=np.uint8))&3).ravel()[:nref]
            counts=np.bincount(codes,minlength=4);called=nref-int(counts[1]);ac=int(2*counts[0]+counts[2]);af1=ac/(2*called)
            freq.append(dict(rsid=rs,position=row.position,reference_A1=row.allele1,reference_A2=row.allele2,
                reference_AF=af1,reference_MAC=min(ac,2*called-ac),missing_rate=1-called/nref,
                gwas_AF=row.effect_allele_frequency,AF_difference=abs(af1-row.effect_allele_frequency),
                z=row.z,n=row.n,info=row['info']))
            if rs in idx:
                dosage=np.array([2.,np.nan,1.,0.])[codes];dosage-=2*af1;dosage[np.isnan(dosage)]=0
                assert np.linalg.norm(dosage)>0;matrix[idx[rs]]=dosage/np.linalg.norm(dosage)
    q=pd.DataFrame(freq).set_index('rsid',drop=False)
    cached=pd.read_csv(src/'ld.variant_qc.tsv',sep='\t').set_index('rsid').loc[s.index]
    assert np.allclose(q.reference_AF,cached.ld_a1_frequency,rtol=0,atol=1e-12)
    assert np.allclose(q.missing_rate,cached.missing_rate,rtol=0,atol=1e-12)
    q.to_csv(out/'all_variant_frequency_QC.tsv.gz',sep='\t',index=False)
    native=matrix@matrix.T;del matrix
    positions=[s.index.get_loc(rs) for rs in ids]; selected_rows={p:j for j,p in enumerate(positions)}
    stored=np.empty_like(native);target_i=s.index.get_loc(TARGET);target_col=np.empty(len(s));target_row=None
    h=hashlib.sha256();diagmax=0.;maxabs=0.;stat=core.ld_stat()
    with (src/'ld.ld').open('rb') as f:
        for i,line in enumerate(f):
            h.update(line);row=np.fromstring(line.decode(),sep=' ')
            assert len(row)==len(s) and np.isfinite(row).all()
            diagmax=max(diagmax,abs(row[i]-1));maxabs=max(maxabs,float(abs(row).max()))
            target_col[i]=row[target_i]
            if i in selected_rows:stored[selected_rows[i]]=row[positions]
            if i==target_i:target_row=row.copy()
    assert i+1==len(s) and core.ld_stat()==stat
    diff=float(abs(stored-native).max());sym=float(abs(stored-stored.T).max());targetsym=float(abs(target_row-target_col).max())
    assert diagmax<1e-8 and maxabs<=1+1e-8 and sym<1e-8 and targetsym<1e-8 and diff<1e-4
    np.savez_compressed(out/'selected_aggregate_LD.npz',rsids=np.array(ids),stored=stored,native=native)
    # Paired z residuals are descriptive mismatch screens, not calibrated
    # outlier p-values under multiple causal effects.
    pairs=[];diagnostics=[];n=int((src/'n_samples.txt').read_text())
    for j in np.flatnonzero((abs(target_row)>=.8)&(s.index!=TARGET)):
        rs=s.index[j];corr=target_row[j]
        pairs.append(dict(rsid=rs,r=corr,r2=corr*corr,z=float(s.loc[rs,'z']),
            target_z=float(s.loc[TARGET,'z']),pair_z_residual=(s.loc[rs,'z']-corr*s.loc[TARGET,'z'])/np.sqrt(max(1-corr*corr,1e-12)),
            reference_MAC=int(q.loc[rs,'reference_MAC']),AF_difference=float(q.loc[rs,'AF_difference'])))
    pd.DataFrame(pairs,columns=['rsid','r','r2','z','target_z','pair_z_residual','reference_MAC','AF_difference']).to_csv(out/'target_LD_z_diagnostics.tsv',sep='\t',index=False)
    for rank,c in configs.iterrows():
        members=c['config'].split(',');ii=[idx[rs] for rs in members];rr=stored[np.ix_(ii,ii)];zz=s.loc[members,'z'].to_numpy()
        eig,vec=np.linalg.eigh((rr+rr.T)/2);qq=q.loc[members]
        ridge=[]
        for eps in [1e-8,1e-6,1e-4,1e-3]:
            pp=np.linalg.inv((1-eps)*rr+eps*np.eye(len(rr)))
            ridge.append(dict(epsilon=eps,z_quadratic_over_N=float(zz@pp@zz/n),max_abs_conditional_z=float(abs(pp@zz/np.sqrt(np.diag(pp))).max())))
        diagnostics.append(dict(rank=int(rank+1),members=members,config_h2=float(c.h2),
            min_eigenvalue=float(eig[0]),condition_number=float(np.linalg.cond(rr)),
            near_null_z_energy=float(np.sum((vec[:,eig<1e-8].T@zz)**2)),
            MAC_lt20=int((qq.reference_MAC<20).sum()),max_AF_difference=float(qq.AF_difference.max()),ridge_diagnostics=ridge))
    save(out/'top_configuration_diagnostics.json',diagnostics)
    save(out/'summary.json',dict(trait=trait,variants=len(s),reference_n=nref,finemap_n_samples=n,raw_GWAS_sha256=raw_hash,
        all_input_order_alleles_beta_AF_se_n_info_verified=True,all_reference_frequency_matches_cached=True,
        source_LD_sha256=h.hexdigest(),source_LD_stat=stat,selected_LD_variants=len(ids),
        selected_LD_native_max_difference=diff,selected_LD_symmetry_max=sym,target_row_symmetry_max=targetsym,
        full_LD_diagonal_max_error=diagmax,full_LD_max_abs_r=maxabs,
        reference_MAC_lt20=int((q.reference_MAC<20).sum()),AF_difference_gt01=int((q.AF_difference>.1).sum()),
        target=q.loc[TARGET].to_dict(),target_high_LD_pairs=len(pairs),
        top_configs_negative_h2=int((configs.h2<0).sum()),
        representation_audit_pass=True,
        interpretation='Representation audit permits unfiltered cap sensitivity, not scientific QC clearance. No variant exclusion or LD regularization applied. Submatrix numerical and paired-z checks are diagnostics, not full LD spectral validation or calibrated p-values.'))
    print(trait,'AUDIT_PASS',diff,'MAC_LT20',int((q.reference_MAC<20).sum()),flush=True)
    core.prepare(d)
    m=json.loads((d/'inputs/manifest.json').read_text());assert m['ld_sha256']==h.hexdigest()


def combine(root):
    rows=[]
    for t in TRAITS:
        core.SOURCE=source(t);core.collect(root/t)
        summary=json.loads((root/t/'comparison/summary.json').read_text())
        audit_summary=json.loads((root/t/'audit/summary.json').read_text())
        rows.append(dict(trait=t,genetic_sensitivity_screen_pass=summary['genetic_sensitivity_screen_pass'],
            stability_screen_pass=summary['stability_screen_pass'],
            numerical_warnings=summary['numerical_warnings_in_larger_cap_runs'],
            audit_representation_pass=audit_summary['representation_audit_pass'],
            reference_MAC_lt20=audit_summary['reference_MAC_lt20'],
            cap_summaries=summary['cap_summaries'],larger_cap_screen=summary['larger_cap_screen']))
    save(root/'FINAL_SUMMARY.json',dict(target=TARGET,traits=rows,original_results_preserved=True,
        interpretation='FINEMAP sensitivity only. MAFK and AP-1 hypotheses are separate; perturbation cannot establish allelic binding or replace published AP-1 evidence.'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['audit','run','collect']);p.add_argument('--root',required=True,type=Path)
    p.add_argument('--index',type=int,default=0);args=p.parse_args()
    if args.stage=='collect':combine(args.root)
    else:
        t=TRAITS[args.index if args.stage=='audit' else args.index//9];core.SOURCE=source(t);core.TARGET=TARGET
        if args.stage=='audit':audit(args.root,t)
        else:
            assert json.loads((args.root/t/'audit/summary.json').read_text())['representation_audit_pass']
            core.run(args.root/t,args.index%9)
