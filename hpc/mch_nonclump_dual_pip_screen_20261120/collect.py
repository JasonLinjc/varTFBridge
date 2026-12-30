"""Collect all chromosome audits and annotate the existing credible sets for hits."""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd
from screen import ROOT, FP, PREVIOUS


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def gather(parts, typ):
    result=[]
    for c in range(1,23):
        result.extend(json.loads((parts/f'chr{c}.{typ}.json').read_text()))
    return pd.DataFrame(result)


def main(parts,out):
    regions=gather(parts,'regions')
    variants=gather(parts,'variants')
    man=pd.read_csv(ROOT/'manifests/all_loci.tsv',sep='\t')
    assert regions.locus.is_unique and set(regions.locus)==set(man.locus_id)
    assert not variants.duplicated(['locus','rsid']).any()
    v=variants.merge(regions[['locus','FINEMAP_converged','FM_MAP_k','cap_mass','boundary_review','causal_limit_review',
                               'rss_mismatch_s','rss_mismatch_status','iterations']],on='locus',validate='many_to_one')
    v['screen_hit']=v.MAC50_AF01 & v.r2_lead.lt(.1) & v.FINEMAP_converged.eq(True)
    hits=v[v.screen_hit].copy()
    assert len(variants)==sum(regions.nonclump)
    summaries=[]
    for locus,group in hits.groupby('locus'):
        d=ROOT/'loci'/locus
        cs=pd.read_csv(d/'susie/credible_sets.tsv',sep='\t')
        credfiles=list((d/'finemap').glob('output.cred[0-9]*'))
        for row in group.itertuples():
            ids=cs.loc[cs.rsid.eq(row.rsid),'credible_set']
            sets=','.join(f'{s}({sum(cs.credible_set==s)})' for s in ids)
            modelsets={}
            for f in credfiles:
                tab=pd.read_csv(f,sep=r'\s+',comment='#')
                modelsets[int(f.suffix[5:])]=','.join(f'{col}({tab[col].count()})' for col in tab.filter(regex='^cred[0-9]+$') if tab[col].eq(row.rsid).any())
            summaries.append(dict(locus=locus,rsid=row.rsid,SuSiE_CS_with_size=sets,FM_MAP_CS_with_size=modelsets.get(int(row.FM_MAP_k),''),
                                  FM_cs_by_reported_k=json.dumps(modelsets,sort_keys=True)))
    if summaries:
        hits=hits.merge(pd.DataFrame(summaries),on=['locus','rsid'],validate='one_to_one')
    out.mkdir(exist_ok=False)
    for name,t in [('regions',regions),('nonclump_dual_PIP',v),('qualified',hits)]:
        t.to_csv(out/(name+'.tsv'),sep='\t',index=False,na_rep='NA')
    counts={'source':str(ROOT),'previous':PREVIOUS,'screen_job':'redacted','region_status':regions.status.value_counts().to_dict(),
            'regional_variant_counts':{key:int(regions[key].sum()) for key in ['dual','nonclump','mac_af_pass','low_ld_pass']},
            'qualified_variants':len(hits),'qualified_loci':hits.locus.nunique(),
            'ratio_sensitivity':int(hits.ratio_0p8_1p25.sum()),'qualified_k562_raw_fp':int(hits.K562_raw_FOOTPRINT.sum()),
            'frequency_rule':'LD actual MAC >=50 and GWAS vs LD observed A1 frequency absolute difference <=0.01; sensitivity ratio GWAS frequency of LD minor allele / LD minor allele frequency within [0.8,1.25].',
            'checksums':{str(p):sha(p) for p in [ROOT/'manifests/all_loci.tsv',FP,Path(__file__),Path(__file__).with_name('screen.py')]+list((ROOT/'clumps').glob('*.clumped'))+list(out.glob('*.tsv'))}}
    (out/'receipt.json').write_text(json.dumps(counts,indent=2)+'\n')
    print(json.dumps({k:v for k,v in counts.items() if k!='checksums'}))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('parts',type=Path)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    main(args.parts,args.out)
