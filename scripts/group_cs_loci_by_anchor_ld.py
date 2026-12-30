"""Deduplicate overlapping clumps across traits and join groups linked by LD of CS anchors."""
import json
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from audit_multimember_cs_panel import ROOT

PANEL=Path('/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro')
KEY=['trait','locus','k','cs']


def main():
    sel=pd.read_csv(ROOT/'fully_qc_multisets.tsv.gz',sep='\t')
    members=pd.concat([pd.read_csv(f,sep='\t',keep_default_na=False) for f in sorted((ROOT/'traits').glob('*/members.tsv.gz'))])
    members=members.merge(sel[KEY],on=KEY,validate='many_to_one')
    leads=members.sort_values(['conditional_prob','rsid'],ascending=[False,True]).drop_duplicates(KEY)
    assert len(leads)==len(sel)
    groups=leads[['locus']].drop_duplicates().copy()
    groups[['chrom','start','end']]=groups.locus.str.extract(r'chr(\d+)_(\d+)_(\d+)$').astype(int)
    mapping={}; gid=0;lastchrom=0;right=-1
    for row in groups.sort_values(['chrom','start','end']).itertuples():
        if row.chrom!=lastchrom or row.start>right:gid+=1;right=row.end;lastchrom=row.chrom
        else:right=max(right,row.end)
        mapping[row.locus]=gid
    parents=list(range(gid+1))
    def find(i):
        while parents[i]!=i:
            parents[i]=parents[parents[i]];i=parents[i]
        return i
    def unite(a,b):
        a,b=find(a),find(b)
        if a!=b:parents[b]=a
    leads['physical_group']=leads.locus.map(mapping)
    leads['chrom']=leads.key.str.split(':').str[0].astype(int)
    n_pairs=0;missing=[]
    for chrom,d in leads.groupby('chrom'):
        prefix=PANEL/f'UKB_Random25K_Euro_Unrelated_chr{chrom}_GEL'
        targets=sorted(set(d.rsid));targetset=set(targets);offsets={}
        gps=d.groupby('rsid').physical_group.agg(set).to_dict()
        with Path(str(prefix)+'.fam').open() as f: n=sum(1 for _ in f)
        assert n==24986
        with Path(str(prefix)+'.bim').open() as f:
            for i,line in enumerate(f):
                parts=line.split();rs=parts[1]
                if rs in targetset:
                    assert rs not in offsets
                    offsets[rs]=i
        missing.extend(targetset-set(offsets))
        targets=[r for r in targets if r in offsets]
        mat=np.empty((len(targets),n));width=(n+3)//4
        with Path(str(prefix)+'.bed').open('rb') as f:
            assert f.read(3)==b'\x6c\x1b\x01'
            for i,rs in enumerate(targets):
                f.seek(3+offsets[rs]*width)
                b=np.frombuffer(f.read(width),dtype='uint8')
                codes=((b[:,None]>>np.array([0,2,4,6],dtype='uint8')) & 3).ravel()[:n]
                g=np.array([2.,np.nan,1.,0.])[codes]
                g-=np.nanmean(g);g[np.isnan(g)]=0
                norm=np.sqrt(np.sum(g*g))
                assert norm>0
                mat[i]=g/norm
                occ=sorted(gps[rs])
                for other in occ[1:]:unite(occ[0],other)
        rr=mat@mat.T
        for i,j in zip(*np.where(np.triu(rr**2>=.1,k=1))):
            for a in gps[targets[i]]:
                for b in gps[targets[j]]:
                    if a!=b:unite(a,b);n_pairs+=1
    sel['physical_group']=sel.locus.map(mapping)
    sel['LD_group']=sel.physical_group.map(find)
    sel['fp_only_chain_ai_chip']=sel.n_fp.eq(1)&sel.n_chain_ai_chip.eq(1)
    bygroup=sel.groupby('LD_group').agg(any_fp=('n_fp',lambda s:bool(s.gt(0).any())),
        one_fp=('n_fp',lambda s:bool(s.eq(1).any())),any_chain_ai_chip=('n_chain_ai_chip',lambda s:bool(s.gt(0).any())),
        unique_fp_chain_ai_chip=('fp_only_chain_ai_chip','max'))
    sel.to_csv(ROOT/'sets_with_anchor_groups.tsv.gz',sep='\t',index=False)
    strong_sets=sel[sel.fp_only_chain_ai_chip]
    matched=members[members.fp.ne('')].merge(strong_sets[KEY],on=KEY,validate='many_to_one')
    strong=strong_sets.merge(matched[KEY+['rsid','key','pip','fp']],on=KEY,validate='one_to_one')
    strong.to_csv(ROOT/'small/strong_trait_sets.tsv',sep='\t',index=False)
    summary=dict(physical_groups=gid,LD_groups=len(bygroup),unique_anchor_rsids=leads.rsid.nunique(),
                 missing_anchors=sorted(set(missing)),cross_window_pair_merges_tested_positive=n_pairs,
                 groups_with={c:int(bygroup[c].sum()) for c in bygroup},
                 rule='One highest conditional-probability member per retained CS; tie by rsid; unite overlapping windows then unite within-chromosome anchor pairs with UKB25K r2>=0.1. Independence is defined at anchors, not all CS members.')
    (ROOT/'small/anchor_ld_groups.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary))


if __name__=='__main__':
    main()
