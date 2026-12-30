"""Replay one frozen regional selection and audit its results without fitting a model."""
import argparse
from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd


def read(path, **kw):
    return pd.read_csv(path, sep='\t', **kw)


def space(path, **kw):
    return pd.read_csv(path, sep=r'\s+', **kw)


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def main(root, locus, out):
    out.mkdir(exist_ok=False)
    d = root/'loci'/locus
    manifest = read(root/'manifests/all_loci.tsv').set_index('locus_id').loc[locus]
    c, lo, hi = int(manifest.chrom), int(manifest.start), int(manifest.end)
    lead = manifest.lead_variant
    paths = [root/'manifests/all_loci.tsv',root/'regions.tsv',root/f'clumps/chr{c}.clumped',
             root/f'qc/clump_chr{c}.json'] + [d/p for p in [
                 'input_qc.tsv','ld_summary_qc.json','summary.raw.tsv','variants.extract','summary.tsv','ld.snplist',
                 'ld.variant_qc.tsv','finemap/master','finemap/input.z','finemap/output.snp','finemap/output.log_sss',
                 'susie/pip.tsv','susie/credible_sets.tsv','susie/diagnostics.tsv','susie/success','finemap/success']]
    assert [lo,hi]==read(paths[1]).set_index('locus_id').loc[locus,['start','end']].tolist()
    raw=read(d/'summary.raw.tsv').set_index('rsid',verify_integrity=True)
    assert raw.index.tolist()==(d/'variants.extract').read_text().split() and raw.p.idxmin()==lead
    source = root/f'loci/native_hg38_chr{c}_sourceall/summary.raw.tsv'
    rs=[]
    for chunk in read(source,usecols=['rsid','position'],chunksize=100000):
        rs.extend(chunk.loc[chunk.position.between(lo,hi),'rsid'])
    assert rs==raw.index.tolist()
    params=json.loads(paths[3].read_text())
    flank=params['padding_bp']
    plink=space(paths[2])
    clumps=plink.loc[plink.BP.between(lo,hi)].copy()
    memberships=defaultdict(list)
    rows=[]
    for x in clumps.itertuples():
        sp2=[] if pd.isna(x.SP2) or x.SP2=='NONE' else [re.sub(r'\(\d+\)$','',i) for i in x.SP2.split(',')]
        ids=[x.SNP]+sp2
        pos=raw.loc[ids,'position']
        assert pos.iloc[0]==x.BP
        rows.append({'index_snp':x.SNP,'index_position':x.BP,'PLINK_index_p':x.P,'reported_SP2':len(sp2),
                     'min_member_pos':pos.min(),'max_member_pos':pos.max(),
                     'padded_start':max(1,pos.min()-flank),'padded_end':pos.max()+flank})
        for key in ids:
            memberships[key].append(x.SNP)
    spans=pd.DataFrame(rows).sort_values('padded_start')
    a,b=spans.iloc[0][['padded_start','padded_end']]
    for x in spans.iloc[1:].itertuples():
        assert x.padded_start<=b
        b=max(b,x.padded_end)
    assert (a,b)==(lo,hi)
    final=read(d/'summary.tsv').set_index('rsid',verify_integrity=True)
    order=final.index.tolist()
    assert order==(d/'ld.snplist').read_text().split()
    z=space(d/'finemap/input.z').set_index('rsid',verify_integrity=True)
    fm=space(d/'finemap/output.snp').sort_values('index').set_index('rsid',verify_integrity=True)
    su=read(d/'susie/pip.tsv').set_index('rsid',verify_integrity=True)
    ref=read(d/'ld.variant_qc.tsv').set_index('rsid',verify_integrity=True)
    for tbl in [fm,z,su,ref]:
        assert tbl.index.tolist()==order
    for tbl in [fm,z,su]:
        for field in ['position','allele1','allele2']:
            assert final[field].equals(tbl[field])
    assert fm['index'].tolist()==list(range(1,len(final)+1))
    assert fm.prob.between(0,1).all() and su.pip.between(0,1).all()
    master=pd.read_csv(d/'finemap/master',sep=';').iloc[0]
    assert Path(master.ld)==d/'ld.ld' and Path(master.z)==d/'finemap/input.z'
    idx=order.index(lead)
    with (d/'ld.ld').open('rb') as f:
        for j,line in enumerate(f):
            if j==idx:
                r=np.fromstring(line.decode(),sep=' ')
                break
    assert len(r)==len(order) and np.isfinite(r).all() and np.max(abs(r))<=1+1e-10 and abs(r[idx]-1)<1e-10
    fit=final[['chromosome','position','allele1','allele2','p','effect_allele_frequency','ld_minor_allele_count']].copy()
    fit['LD_A1_frequency_actual']=ref.ld_a1_frequency
    fit['LD_missing_rate']=ref.missing_rate
    fit['GWAS_LD_abs_A1_freq_difference']=(fit.effect_allele_frequency-ref.ld_a1_frequency).abs()
    fit['LD_order_1based']=fm['index']
    fit['r_with_region_lead']=r
    fit['r2_with_region_lead']=r**2
    fit['FINEMAP_PIP']=fm.prob
    fit['SuSiE_PIP']=su.pip
    cs=read(d/'susie/credible_sets.tsv')
    fit['SuSiE_CS']=cs.groupby('rsid').credible_set.agg(lambda s:','.join(s))
    for cred in sorted((d/'finemap').glob('output.cred[0-9]*')):
        paths.append(cred)
        tab=space(cred,comment='#')
        labels=defaultdict(list)
        for col in tab.filter(regex=r'^cred\d+$'):
            for key in tab[col].dropna():
                assert key in fit.index
                labels[key].append(col)
        fit['FINEMAP_CS_k'+cred.suffix[5:]]=pd.Series({k:','.join(v) for k,v in labels.items()})
    fit['clump_index_ids']=[';'.join(memberships.get(key,[])) for key in order]
    fit['clump_role']=['index' if key in set(clumps.SNP) else 'SP2' if key in memberships else 'regional_only' for key in order]
    raw_roles=raw[['position']].copy()
    raw_roles['clump_index_ids']=[';'.join(memberships.get(key,[])) for key in raw.index]
    raw_roles['in_both_fits']=raw.index.isin(final.index)
    assert final.index.isin(raw.index).all()
    published=read(d/'input_qc.tsv').set_index('metric').value
    assert int(published['variants_raw'])==len(raw) and int(published['ld_rows'])==len(order)
    def write(tbl,name,index=False):
        tbl.to_csv(out/name,sep='\t',index=index,na_rep='NA',mode='x')
    write(clumps,'plink_clumps.tsv')
    write(spans,'clump_spans.tsv')
    write(fit,'fitted_snps.tsv.gz',True)
    write(raw_roles.loc[~raw_roles.in_both_fits],'not_fitted.tsv',True)
    low=fit.r2_with_region_lead.lt(.1)
    high=(fit.FINEMAP_PIP.ge(.5)|fit.SuSiE_PIP.ge(.5))
    write(fit.loc[high & low],'low_ld_high_pip.tsv',True)
    write(fit.loc[[lead]+[k for k in clumps.SNP if k!=lead]],'clump_index_pips.tsv',True)
    params_final=dict(locus=locus,selection='First multi-clump chr1 region in coordinate order with fewer than 9500 harmonized regional variants and both method outputs.',region_lead=lead,
                      start=lo,end=hi,source=str(root),chromosome_summary=str(source),plink_qc=params,
                      n_raw=len(raw),n_fitted=len(fit),n_clump_distinct=len(memberships),n_in_clumps_and_fitted=int(fit.clump_role.ne('regional_only').sum()),
                      n_low_ld=int(low.sum()),low_ld_PIP_counts={str(v):{'FINEMAP':int((low & fm.prob.ge(v)).sum()),'SuSiE':int((low & su.pip.ge(v)).sum()),'both':int((low & fm.prob.ge(v) & su.pip.ge(v)).sum())} for v in [.1,.5,.9]},
                      ld_file=str(d/'ld.ld'),ld_bytes=(d/'ld.ld').stat().st_size,lead_row_1based=idx+1,
                      lead_row_sha256=hashlib.sha256(line).hexdigest(),input_sha256={str(p):digest(p) for p in paths},
                      ld_qc=json.loads((d/'ld_summary_qc.json').read_text()),susie_diagnostics=read(d/'susie/diagnostics.tsv',dtype=str,keep_default_na=False).set_index('metric').value.to_dict())
    (out/'audit.json').write_text(json.dumps(params_final,indent=2)+'\n')
    print(json.dumps({k:v for k,v in params_final.items() if k in ['n_raw','n_fitted','n_clump_distinct','n_in_clumps_and_fitted','n_low_ld','low_ld_PIP_counts']}))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('root',type=Path)
    ap.add_argument('locus')
    ap.add_argument('out',type=Path)
    ar=ap.parse_args()
    main(ar.root,ar.locus,ar.out)
