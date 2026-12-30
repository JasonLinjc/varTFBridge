"""Add frozen K562 DNase background strata to the same credible-set universe."""
import bisect,gzip,json,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from integrate import ROOT as R,B,sha,save_json
p=B/'foodie_motif_perturbation_pilot_20261021/resources'
bg=pd.read_csv(R/'evidence/unique_CS_background_GPN.tsv.gz',sep='\t')
cand=pd.read_csv(R/'small/all210_GPN_overlay.tsv',sep='\t')
manifest=[]
for acc in ['ENCFF821KDJ','ENCFF433TIR']:
    f=p/'input'/f'{acc}.bed.gz';meta=json.loads((p/'metadata'/f'{acc}.json').read_text())
    assert hashlib.md5(f.read_bytes()).hexdigest()==meta['md5sum']
    chrom={}
    with gzip.open(f,'rt') as h:
        for line in h:
            s=line.split();chrom.setdefault(s[0].removeprefix('chr'),[]).append((int(s[1]),int(s[2])))
    intervals={}
    for ch,items in chrom.items():
        merged=[]
        for a,b in sorted(items):
            if merged and a<=merged[-1][1]:merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
            else:merged.append((a,b))
        intervals[ch]=([a for a,b in merged],[b for a,b in merged])
    flags=[]
    for k in bg.key:
        ch,pos,alleles=k.split(':');a=int(pos)-1;b=a+len(alleles.split('>')[0]);starts,ends=intervals.get(ch,([],[]));i=bisect.bisect_right(starts,a)-1
        flags.append(i>=0 and ends[i]>=b)
    bg[acc]=flags
    manifest.append(dict(path=str(f),sha256=sha(f),md5_verified=True,metadata=str(p/'metadata'/f'{acc}.json'),assay='DNase-seq',cell='K562',assembly='hg38',version='frozen ENCSR000EOT historical matched peak panel, not newest reprocessing'))
bg['K562_DNase_union']=bg.ENCFF821KDJ|bg.ENCFF433TIR
bg['K562_DNase_both']=bg.ENCFF821KDJ&bg.ENCFF433TIR
bg.to_csv(R/'evidence/CS_background_GPN_DNase.tsv.gz',sep='\t',index=False)
c=cand[['variant_key','rsid']].merge(bg[['key','ENCFF821KDJ','ENCFF433TIR','K562_DNase_union','K562_DNase_both']].rename(columns={'key':'variant_key'}),on='variant_key',validate='one_to_one')
counts=[]
for label,mask in [('FP',bg.comparison_group.eq('raw_FOODIE_FP_member')),('nonFP',bg.comparison_group.eq('non_FP_CS_member')),('nonFP_DNase_union',bg.comparison_group.eq('non_FP_CS_member')&bg.K562_DNase_union),('nonFP_DNase_both',bg.comparison_group.eq('non_FP_CS_member')&bg.K562_DNase_both)]:
    d=bg.loc[mask]
    for m in ['P','M','V']:
        vals=np.sort(d[f'gpn_{m}_abs_llr_calibrated'].dropna().to_numpy())
        counts.append(dict(universe=label,model=m,total=len(d),measured=len(vals),median=float(np.median(vals))))
        if label.startswith('nonFP_DNase'):
            target=cand[f'gpn_{m}_abs_llr_calibrated'].to_numpy()
            c[f'GPN_{m}_{label}_percentile']=np.where(np.isfinite(target),(np.searchsorted(vals,target,'left')+np.searchsorted(vals,target,'right'))/(2*len(vals)),np.nan)
c.to_csv(R/'small/candidates_DNase_background_GPN.tsv',sep='\t',index=False)
pd.DataFrame(counts).to_csv(R/'small/DNase_background_coverage.tsv',sep='\t',index=False)
save_json(R/'metadata/DNase_background_sources.json',manifest)
print('DNase background complete',len(c))
