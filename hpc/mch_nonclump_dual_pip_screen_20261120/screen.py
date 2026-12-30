"""Audit frozen MCH results, one chromosome per process. Writes a fresh screen only."""
import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path('/__vartfbridge__/work/mch_regenie_clump_susie_finemap_hg38_20260918')
PREVIOUS = 'MCHclump_chr1_11265487_12512461'
OVERSIZED = 'MCHclump_chr6_23495329_38346725'
FP = ROOT.parent/'varTFBridge/foodie_three_cell_20261020/input/K562_NDR_Called_Footprints.bed'


def tsv(p, **kw):
    return pd.read_csv(p, sep='\t', **kw)


def clump_members(row):
    members = {row.SNP}
    if pd.notna(row.SP2) and row.SP2 != 'NONE':
        members.update(re.sub(r'\(\d+\)$','',s) for s in row.SP2.split(','))
    return members


def metrics(p):
    return dict(tsv(p, dtype=str, keep_default_na=False).values)


def scan(m, members, fp):
    loc = ROOT/'loci'/m.locus_id
    diagdir = loc/'susie'
    if m.locus_id == OVERSIZED:
        loc = ROOT.parent/'erythroid15_oversized_joint_hg38_20260921/traits/MCH/loci'/m.locus_id
        diagdir = ROOT.parent/'mch_oversized_staged_20260928/susie_diagnostics'
    audit = dict(locus=m.locus_id, lead=m.lead_variant, location=str(loc),susie_source=str(diagdir),
                 comparable=False, dual=0, nonclump=0, mac_af_pass=0, low_ld_pass=0)
    hits = []
    if m.locus_id == PREVIOUS:
        return dict(audit,status='previous_example_excluded'), hits
    if not (diagdir/'pip.tsv').is_file():
        return dict(audit,status='missing_SuSiE',finemap_output=(loc/'finemap/output.snp').is_file()), hits
    diag = metrics(diagdir/'diagnostics.tsv')
    audit.update(diag)
    if diag['converged'] != 'TRUE':
        return dict(audit,status='SuSiE_nonconverged',finemap_output=(loc/'finemap/output.snp').is_file()), hits
    fmdir = loc/'finemap'
    fm = pd.read_csv(fmdir/'output.snp',sep=r'\s+',usecols=['index','rsid','position','allele1','allele2','prob']).sort_values('index').set_index('rsid',verify_integrity=True)
    su = tsv(diagdir/'pip.tsv',usecols=['rsid','position','allele1','allele2','pip']).set_index('rsid',verify_integrity=True)
    assert fm.index.equals(su.index) and fm.index.tolist()==(loc/'ld.snplist').read_text().split()
    for f in ['position','allele1','allele2']:
        assert fm[f].equals(su[f])
    assert fm.prob.between(0,1).all() and su.pip.between(0,1).all()
    log = (fmdir/'output.log_sss').read_text()
    cap = int(re.search(r'n-causal-snps\s+: (\d+)',log)[1])
    post = dict((int(k),float(v)) for k,v in re.findall(r'^\s*(\d+) -> ([\d.eE+\-]+)', log.split('Post-Pr(# of causal SNPs is k)')[-1],re.M))
    audit.update(FINEMAP_converged=bool(re.search(r'converged after \d+ iterations',log)),FM_kmax=cap,cap_mass=post.get(cap,np.nan),FM_MAP_k=max(post,key=post.get))
    audit.update(status='screened',comparable=True)
    dual = fm.loc[fm.prob.ge(.5) & su.pip.ge(.5)].index
    nonclump = [v for v in dual if v not in members]
    audit.update(dual=len(dual),nonclump=len(nonclump))
    if not nonclump:
        return audit,hits
    summary = tsv(loc/'summary.tsv').set_index('rsid', verify_integrity=True)
    qc = tsv(loc/'ld.variant_qc.tsv').set_index('rsid',verify_integrity=True)
    assert all(tb.index.equals(fm.index) for tb in [summary,qc])
    for f in ['position','allele1','allele2']:
        assert fm[f].equals(summary[f])
    assert m.lead_variant==tsv(loc/'summary.raw.tsv',usecols=['rsid','p']).set_index('rsid').p.idxmin()
    lead_ix = fm.index.get_indexer([m.lead_variant])[0]
    audit['lead_present_in_fitted_LD'] = bool(lead_ix >= 0)
    ldfile = loc/'ld.ld'
    master=pd.read_csv(fmdir/'master',sep=';').iloc[0]
    assert Path(master.ld).resolve()==ldfile.resolve()
    n_ref=int(diag['ld_reference_n'])
    for v in nonclump:
        s=summary.loc[v]
        g=qc.loc[v]
        af=float(g.ld_a1_frequency)
        missing=round(n_ref*g.missing_rate)
        mac=round(2*(n_ref-missing)*min(af,1-af))
        assert abs(mac-2*(n_ref-missing)*min(af,1-af))<.05
        afdiff=abs(s.effect_allele_frequency-af)
        ratio=(s.effect_allele_frequency if af<=.5 else 1-s.effect_allele_frequency)/min(af,1-af)
        hits.append(dict(locus=m.locus_id,chr=m.chrom,lead=m.lead_variant,lead_pos=m.lead_position,
                         rsid=v,pos=s.position,A1=s.allele1,A2=s.allele2,GWAS_P=s.p,beta_A1=s.beta,
                         GWAS_A1_freq=s.effect_allele_frequency,LD_A1_freq=af,LD_MAC_actual=mac,abs_freq_diff=afdiff,
                         minor_allele_freq_ratio=ratio,ratio_0p8_1p25=.8<=ratio<=1.25,
                         MAC50_AF01=(mac>=50 and afdiff<=.01),FINEMAP_PIP=fm.at[v,'prob'],SuSiE_PIP=su.at[v,'pip'],
                         region_lead_FM_PIP=fm.at[m.lead_variant,'prob'] if lead_ix>=0 else None,
                         region_lead_SuSiE_PIP=su.at[m.lead_variant,'pip'] if lead_ix>=0 else None,
                         SNP_order_1based=int(fm.at[v,'index']),lead_order_1based=int(lead_ix+1) if lead_ix>=0 else None,
                         K562_raw_FOOTPRINT=bool(((fp.Start<=s.position-1)&(fp.End>s.position-1)).any()),
                         r_lead=np.nan,r2_lead=np.nan))
    eligible=[h for h in hits if h['MAC50_AF01']]
    audit['mac_af_pass']=len(eligible)
    if eligible and lead_ix < 0:
        audit['LD_status'] = 'region_lead_absent_from_fitted_matrix'
    if eligible and lead_ix >= 0:
        with ldfile.open('rb') as fh:
            for _ in range(lead_ix):
                next(fh)
            row=np.fromstring(next(fh).decode(),sep=' ')
        assert len(row)==len(su) and np.isfinite(row).all() and np.abs(row).max()<=1+1e-10 and abs(row[lead_ix]-1)<1e-10
        for h in eligible:
            r=float(row[h['SNP_order_1based']-1])
            h.update(r_lead=r,r2_lead=r*r)
        audit['low_ld_pass']=sum(h['r2_lead']<.1 for h in eligible)
    return audit,hits


def main(chrom,out):
    fp=tsv(FP,usecols=['Chrom','Start','End'])
    fp=fp.loc[fp.Chrom.eq('chr'+str(chrom))]
    man=tsv(ROOT/'manifests/all_loci.tsv')
    clump=pd.read_csv(ROOT/f'clumps/chr{chrom}.clumped',sep=r'\s+')
    members=set()
    for row in clump.itertuples():
        members.update(clump_members(row))
    audit,hits=[],[]
    for m in man.loc[man.chrom.eq(chrom)].itertuples():
        row,pairs=scan(m,members,fp)
        audit.append(row)
        hits.extend(pairs)
    for label,rows in [('regions',audit),('variants',hits)]:
        with (out/f'chr{chrom}.{label}.json').open('x') as f:
            json.dump(rows,f,default=lambda x:x.item())

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('chrom',type=int)
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    main(args.chrom,args.out)
