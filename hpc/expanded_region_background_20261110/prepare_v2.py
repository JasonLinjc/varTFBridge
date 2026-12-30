"""Expand measured FINEMAP SNPs in the frozen previous regional universe."""
import argparse
import hashlib
import json
from collections import defaultdict, Counter
from pathlib import Path

import numpy as np
import pandas as pd

B=Path('/__vartfbridge__/work/varTFBridge')
R=B/'expanded_region_background_20261110'
OLD=B/'component_comparison_20261110'
TRAITS=['HC','HLDRC','HLSRP','HP','IRF','MCH','MCHC','MCV','MRV','MSCV','RBC','RBCDW','RC','RP']


def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for a in iter(lambda:f.read(8*1024*1024),b''):h.update(a)
    return h.hexdigest()


def interval_index(paths,header):
    by=defaultdict(list)
    for p in paths:
        d=pd.read_csv(p,sep='\t',header=header,usecols=([0,1,2] if header is None else ['Chrom','Start','End']))
        for c,s,e in d.itertuples(index=False,name=None):by[c].append((int(s),int(e)))
    out={}
    for c,iv in by.items():
        merged=[]
        for s,e in sorted(iv):
            if merged and s<=merged[-1][1]:merged[-1][1]=max(e,merged[-1][1])
            else:merged.append([s,e])
        arr=np.array(merged);out[c]=(arr[:,0],arr[:,1])
    return out


def overlaps(d,idx):
    result=pd.Series(False,index=d.index)
    for c,z in d.groupby('hg38_chrom'):
        c=str(c);c=c if c.startswith('chr') else 'chr'+c
        if c not in idx:continue
        s,e=idx[c];pos=pd.to_numeric(z.hg38_pos).to_numpy()-1
        j=np.searchsorted(s,pos,side='right')-1
        result.loc[z.index]=(j>=0)&(pos<e[np.maximum(0,j)])
    return result


def main(task):
    trait=TRAITS[task];out=R/'traits_v2'/trait;out.mkdir(parents=True,exist_ok=False)
    old=pd.read_csv(OLD/'evidence/original_memberships_preserved.tsv.gz',sep='\t')
    regions=set(old.loc[old.trait.eq(trait),'locus'])
    audit=pd.read_csv(B/'foodie_erythroid14_projection_20261022/input_audit/locus_artifact_qc.tsv',sep='\t',dtype=str)
    a=audit[audit.trait.eq(trait)&audit.locus_id.isin(regions)].copy()
    assert set(a.locus_id)==regions and a.locus_id.is_unique
    assert a.finemap_artifact_complete.eq('True').all() and a.kmax10_saturation_screen.eq('False').all()
    a.to_csv(out/'frozen_regions.tsv',sep='\t',index=False)
    peaks=[B/f'foodie_motif_perturbation_pilot_20261021/resources/input/{acc}.bed.gz' for acc in ['ENCFF821KDJ','ENCFF433TIR']]
    fp=B/'foodie_three_cell_20261020/input/K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz'
    dnase=interval_index(peaks,None);foot=interval_index([fp],0)
    path=B.parent/f'finemap_gctb_foodie_ai_20261010/panel/traits/{trait}/finemap_gctb_all.tsv.gz'
    records=[];rejected=[];counts=Counter()
    for chunk in pd.read_csv(path,sep='\t',dtype=str,keep_default_na=False,chunksize=150000):
        counts['total_panel_rows']+=len(chunk)
        d=chunk[chunk.locus_id.isin(regions)].copy();counts['frozen_region_rows']+=len(d)
        snv=d.variant_key.str.fullmatch(r'\d+:\d+:[ACGT]>[ACGT]')
        counts['non_SNV_or_unresolved_key']+=int((~snv).sum());d=d[snv].copy()
        acc=overlaps(d,dnase);counts['outside_frozen_DNase_union']+=int((~acc).sum());d=d[acc].copy()
        pip=pd.to_numeric(d.finemap_pip,errors='coerce')
        conditions={'reference':d.reference_status.eq('reference_validated_normalized'),
            'normalized_unique':d.normalized_duplicate_key.eq('False'),
            'original_MAC_screen':d.low_ld_mac_lt20.eq('False'),
            'measured_valid_FINEMAP_PIP':pip.notna()&np.isfinite(pip)&pip.between(0,1),
            'original_finemap_unique':d.finemap_duplicate_key.eq('False')}
        good=np.logical_and.reduce([s.to_numpy() for s in conditions.values()])
        reason=pd.Series('',index=d.index)
        for name,v in conditions.items():
            counts['excluded_'+name]+=int((~v).sum());reason.loc[~v]+=name+';'
        bad=d.loc[~good,['trait','locus_id','rsid','variant_key','finemap_pip','reference_status','scientific_qc']].copy()
        bad['new_exclusion_reason']=reason.loc[bad.index];rejected.append(bad)
        d=d[good].copy();d['expanded_raw_FP_overlap']=overlaps(d,foot)
        d['expanded_eligibility']='same_frozen_region_measured_FINEMAP_basic_variant_QC'
        records.append(d)
    result=pd.concat(records,ignore_index=True)
    assert not result.duplicated(['trait','locus_id','variant_key']).any()
    result.to_csv(out/'accessible_measured_members.tsv.gz',sep='\t',index=False)
    pd.concat(rejected,ignore_index=True).to_csv(out/'exclusions.tsv.gz',sep='\t',index=False)
    state=dict(trait=trait,region_n=len(regions),eligible_member_n=len(result),unique_variants=result.variant_key.nunique(),
        FP_members=int(result.expanded_raw_FP_overlap.sum()),counts=dict(counts),
        source=str(path),source_sha256=sha(path),original_PIP_and_QC_columns_preserved=True,
        no_PIP_imputation=True,region_QC_scope='original artifact and kmax10 screen only; search/LD sensitivity flags retained',
        output_sha256=sha(out/'accessible_measured_members.tsv.gz'),
        annotation_sources={str(p):sha(p) for p in peaks+[fp]})
    (out/'COMPLETE.json').write_text(json.dumps(state,indent=2)+'\n')
    print(json.dumps(state),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--task',type=int,required=True)
    main(parser.parse_args().task)
