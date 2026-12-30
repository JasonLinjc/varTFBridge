"""Cross-check the selected candidate row against every original clump index."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from screen import ROOT,clump_members,tsv,metrics

def main(out,variant):
    cohort=tsv(out/'qualified.tsv')
    h=cohort.loc[cohort.rsid.eq(variant)].iloc[0]
    region=tsv(ROOT/'manifests/all_loci.tsv').set_index('locus_id').loc[h.locus]
    d=ROOT/'loci'/h.locus
    before=tsv(d/'summary.raw.tsv').set_index('rsid',verify_integrity=True)
    summary=tsv(d/'summary.tsv').set_index('rsid',verify_integrity=True)
    ids=(d/'ld.snplist').read_text().split()
    assert list(summary.index)==ids and before.p.idxmin()==region.lead_variant
    z=pd.read_csv(d/'finemap/input.z',sep=r'\s+')
    assert z.rsid.tolist()==ids and all(summary[f].tolist()==z[f].tolist() for f in ['allele1','allele2','position'])
    with (d/'ld.ld').open('rb') as f:
        for _ in range(ids.index(variant)):
            next(f)
        row=np.fromstring(next(f).decode(),sep=' ')
    assert len(row)==len(ids) and abs(row[ids.index(variant)]-1)<1e-10
    assert np.isclose(row[ids.index(h.lead)],h.r_lead,rtol=0,atol=1e-10)
    old=pd.read_csv(ROOT/f'clumps/chr{h.chr}.clumped',sep=r'\s+')
    spans=[]
    member_union=set()
    for x in old.loc[old.BP.between(region.start,region.end)].itertuples():
        members=clump_members(x)
        assert variant not in members
        member_union.update(members)
        coords=before.loc[sorted(members),'position']
        spans.append(dict(plink_index=x.SNP,position=x.BP,PLINK_P=x.P,reported_SP2=len(members)-1,
                          padded_start=max(1,int(coords.min())-500000),padded_end=int(coords.max())+500000,
                          r2_with_candidate=row[ids.index(x.SNP)]**2 if x.SNP in ids else None))
    spans=pd.DataFrame(spans).sort_values('padded_start')
    lo,hi=spans.iloc[0][['padded_start','padded_end']]
    for t in spans.iloc[1:].itertuples():
        assert t.padded_start<=hi
        hi=max(hi,t.padded_end)
    assert (lo,hi)==(region.start,region.end)
    spans.to_csv(out/'case_clumps.tsv',mode='x',index=False,sep='\t')
    rec=dict(variant=variant,locus=h.locus,lead=h.lead,clump_unique_variants=len(member_union),
             regional_harmonized=len(before),fitted=len(ids),candidate_in_regional_extract=variant in (d/'variants.extract').read_text().split(),
             reference_qc=json.loads((d/'ld_summary_qc.json').read_text()),SuSiE_diagnostics=metrics(d/'susie/diagnostics.tsv'),
             finemap_log=[s for s in (d/'finemap/output.log_sss').read_text().splitlines() if 'configurations evaluated' in s],
             shared_ld=str(d/'ld.ld'),source=str(d))
    (out/'case_qc.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(spans.to_string(index=False),rec['clump_unique_variants'])
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('out',type=Path)
    ap.add_argument('variant')
    args=ap.parse_args()
    main(args.out,args.variant)
