"""Table-only screen of the archived REGENIE clump fits. LD is read only at FP hits."""
import argparse
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd

BASE=Path('/__vartfbridge__/work')
PROJECT=BASE/'varTFBridge'
PANEL=BASE/'erythroid14_regenie_clump_finemap_hg38_20260919'
INVENTORY=PROJECT/'foodie210_erythroid14_ld_audit_20261113/inventory/panel_ld_inventory.tsv'
FP=PROJECT/'foodie_three_cell_20261020/input/K562_NDR_Called_Footprints.bed'
FA=Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')

def tsv(p,**kw):
    return pd.read_csv(p,sep='\t',**kw)

def space(p,**kw):
    return pd.read_csv(p,sep=r'\s+',**kw)

def members(p):
    ids=set()
    if not p.exists():
        log=p.with_suffix('.log')
        if log.exists() and 'No significant --clump results' in log.read_text():
            return ids
        raise ValueError(f'Missing chromosome clumps: {p}')
    for r in space(p).itertuples():
        ids.add(r.SNP)
        if pd.notna(r.SP2) and r.SP2!='NONE':
            ids.update(re.sub(r'\(\d+\)$','',x) for x in r.SP2.split(','))
    return ids

def read_ref(chrom,pos,length):
    ix=tsv(str(FA)+'.fai',header=None).set_index(0).loc[chrom]
    offset,width,linebytes=int(ix[2]),int(ix[3]),int(ix[4])
    i=pos-1
    with FA.open('rb') as f:
        f.seek(offset+(i//width)*linebytes+i%width)
        return f.read(length+linebytes*(2+length//width)).replace(b'\n',b'').replace(b'\r',b'')[:length].decode().upper()

def audit(m,i,cl,fp):
    d=Path(i.source_region)
    q=dict(trait=m.trait,locus=m.locus_id,lead=m.lead_variant,start=m.start,end=m.end,branch=i.branch,
           source=str(d),ld_status=i.ld_status,prior_FM=i.finemap_execution,dual=0,nonclump=0,mac_af=0,fp_tested=0)
    fmfile=d/'finemap/output.snp'
    sufile=d/'susie/pip.tsv'
    diagnostics=d/'susie/diagnostics.tsv'
    if not (sufile.exists() and diagnostics.exists()):
        return dict(q,status='missing_SuSiE_output'),[]
    suqc=dict(tsv(diagnostics,keep_default_na=False,dtype=str).values)
    q.update(suqc)
    if suqc['converged']!='TRUE':
        return dict(q,status='SuSiE_nonconverged'),[]
    if not fmfile.exists() or i.finemap_execution!='validated_execution' or i.ld_status!='verified_unified':
        return dict(q,status='incomplete_FM_or_LD_provenance'),[]
    log=(d/'finemap/output.log_sss').read_text()
    cap=int(re.search(r'n-causal-snps\s+: (\d+)',log)[1])
    post={int(k):float(v) for k,v in re.findall(r'^\s*(\d+) -> ([\d.eE+\-]+)',log.split('Post-Pr(# of causal SNPs is k)')[-1],re.M)}
    q.update(FM_cap=cap,FM_cap_mass=post[cap],FM_MAP_k=max(post,key=post.get))
    if not re.search(r'converged after \d+ iterations',log):
        return dict(q,status='FM_convergence_unverified'),[]
    fm=space(fmfile,usecols=['rsid','index','position','allele1','allele2','prob']).sort_values('index').set_index('rsid',verify_integrity=True)
    su=tsv(sufile,usecols=['rsid','position','allele1','allele2','pip']).set_index('rsid',verify_integrity=True)
    assert fm.index.equals(su.index) and len(fm)==int(q['variants'])
    assert all(fm[f].equals(su[f]) for f in ['position','allele1','allele2'])
    assert fm.prob.between(0,1).all() and su.pip.between(0,1).all()
    dual=fm.index[fm.prob.ge(.5)&su.pip.ge(.5)]
    pool=[x for x in dual if x not in cl]
    q.update(dual=len(dual),nonclump=len(pool),status='screened')
    hits=[]
    if not pool:
        return q,hits
    summary=tsv(d/'summary.tsv').set_index('rsid',verify_integrity=True)
    qc=tsv(d/'ld.variant_qc.tsv').set_index('rsid',verify_integrity=True)
    assert summary.index.equals(fm.index) and qc.index.equals(fm.index) and (d/'ld.snplist').read_text().split()==fm.index.tolist()
    assert all(summary[f].equals(su[f]) for f in ['position','allele1','allele2'])
    nref=int(q['ld_reference_n'])
    assert nref==24986
    for v in pool:
        s=summary.loc[v]
        a=qc.loc[v]; af=a.ld_a1_frequency; diff=abs(s.effect_allele_frequency-af)
        mac_exact=2*(nref-round(nref*a.missing_rate))*min(af,1-af)
        assert abs(round(mac_exact)-mac_exact)<.05
        if round(mac_exact)<50 or diff>.01:
            continue
        q['mac_af']+=1
        pos=int(s.position); chrom='chr'+str(m.chrom)
        start=pos-1
        near=fp.loc[(fp.Start<start+max(len(s.allele1),len(s.allele2)))&(fp.End>start)]
        if near.empty:
            continue
        ref=read_ref(chrom,pos,max(len(s.allele1),len(s.allele2)))
        alleles=[s.allele1,s.allele2]
        prefix=[v for v in alleles if ref.startswith(v)]
        if not prefix:
            raise ValueError(f'No hg38 allele at {chrom}:{pos} {alleles}')
        if len(prefix)==1:
            REF=prefix[0]
        else:
            # For variable-length alleles the genomic prefix can match both.
            # Use the REGENIE allele0 only when available and genomic-compatible.
            REF=s.source_allele0 if s.source_allele0 in prefix else ''
        ALT=next((a for a in alleles if REF and a!=REF),'')
        anchor=near.loc[near.Start.le(start)]
        span=near.loc[near.Start.lt(start+len(REF))] if REF else near.iloc[:0]
        if anchor.empty and span.empty and REF:
            continue
        mode='anchor' if len(anchor) else ('ref_span_only' if len(span) else 'ambiguous_span')
        intervals=anchor if len(anchor) else (span if len(span) else near)
        ratio=(s.effect_allele_frequency if af<=.5 else 1-s.effect_allele_frequency)/min(af,1-af)
        hits.append(dict(trait=m.trait,locus=m.locus_id,lead=m.lead_variant,lead_pos=m.lead_position,rsid=v,chrom=chrom,pos=pos,REF=REF,ALT=ALT,A1=s.allele1,A2=s.allele2,
                         GWAS_P=s.p,GWAS_A1_freq=s.effect_allele_frequency,LD_A1_freq=af,abs_freq_diff=diff,LD_MAC=int(round(mac_exact)),
                         minor_AF_ratio=ratio,ratio_sensitivity=.8<=ratio<=1.25,FM_PIP=fm.at[v,'prob'],SuSiE_PIP=su.at[v,'pip'],
                         footprint=';'.join(f'{r.Start}-{r.End}' for r in intervals.itertuples()),overlap=mode,
                         LD_row=int(fm.at[v,'index']),r_lead=None,r2_lead=None,identity_checked=bool(REF)))
    if hits:
        q['fp_tested']=len(hits)
        lead=m.lead_variant
        assert tsv(d/'summary.raw.tsv',usecols=['rsid','p']).set_index('rsid').p.idxmin()==lead
        if lead in fm.index:
            ld=d/'ld.ld'
            master=pd.read_csv(d/'finemap/master',sep=';').iloc[0]
            assert Path(master.ld).resolve()==ld.resolve()
            idx=fm.index.get_loc(lead)
            with ld.open('rb') as f:
                for _ in range(idx):
                    next(f)
                r=np.fromstring(next(f).decode(),sep=' ')
            assert len(r)==len(fm) and np.isfinite(r).all() and np.max(abs(r))<=1+1e-9 and abs(r[idx]-1)<1e-9
            for h in hits:
                h['r_lead']=r[h['LD_row']-1]
                h['r2_lead']=h['r_lead']**2
    return q,hits

def main(task,out):
    traits=tsv(PANEL/'traits.tsv').trait.tolist()
    assert len(set(traits))==13 and 'MCH' not in traits
    trait=traits[task//6]; rem=task%6
    root=PANEL/'traits'/trait
    inv=tsv(INVENTORY).query('trait == @trait').set_index('locus_id',verify_integrity=True)
    man=tsv(root/'manifests/all_loci.tsv')
    assert set(inv.index)==set(man.locus_id)
    fp=tsv(FP)
    audit_rows=[]; candidates=[]
    for chrom,g in man.groupby('chrom'):
        if (chrom-1)%6!=rem:
            continue
        ids=members(root/f'clumps/chr{chrom}.clumped')
        chr_fp=fp.loc[fp.Chrom.eq('chr'+str(chrom))]
        for m in g.itertuples():
            row,hits=audit(m,inv.loc[m.locus_id],ids,chr_fp)
            audit_rows.append(row);candidates.extend(hits)
    with (out/f'{task}.json').open('x') as f:
        json.dump(dict(regions=audit_rows,hits=candidates),f,default=lambda x:x.item())

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('task',type=int)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    main(a.task,a.out)
