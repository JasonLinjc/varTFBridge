#!/usr/bin/env python3
"""Independent scalar GC checks and selection/leave-chromosome diagnostics."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from assess_mch_cre_ld_feasibility import read, save, sha, write_json


def main(root,out):
    out.mkdir(parents=True,exist_ok=False)
    receipt=json.loads((root/'COMPLETE.json').read_text())
    for name,value in receipt['outputs'].items():assert sha(root/name)==value
    provenance=json.loads((root/'summary.json').read_text())
    for path,value in provenance['inputs'].items():assert sha(path)==value
    summary=read(root/'gc_matching_summary.tsv',dtype={'ld_threshold':str})
    selected=read(root/'selected_controls.tsv.gz',dtype={'ld_threshold':str})
    loco=read(root/'leave_one_control_chromosome.tsv.gz',dtype={'ld_threshold':str})
    targets=read(root/'target_gc_definitions.tsv')
    index=read(root/'variant_context_index.tsv.gz')
    lookup=pd.Series(index.index,index=index.variant_key)
    seq=np.load(root/'reference_context_201.npy')
    checks=[]
    for path in sorted(root.glob('p*_gc_features.tsv.gz')):
        f=read(path)
        assert f.variant_key.equals(index.variant_key)
        # Exact scalar recomputation for every target/control and dispersed sentinels.
        keys=set(targets.target)|set(selected.control)
        ids=set(lookup.loc[list(keys)])|set(np.linspace(0,len(index)-1,25,dtype=int))
        for i in sorted(ids):
            r=f.iloc[i];s=str(seq[i]);start=100+int(r.motif_start_relative);end=start+int(r.motif_width)
            assert start<=100<end
            for width in [51,101,201]:
                left,right=100-width//2,101+width//2
                full=s[left:right]
                flank=''.join(s[j] for j in range(left,right) if j<start or j>=end)
                for name,sequence in [(f'gc{width}',full),(f'gc{width}_flank',flank)]:
                    value=(sequence.count('G')+sequence.count('C'))/len(sequence) if sequence and set(sequence)<=set('ACGT') else np.nan
                    np.testing.assert_allclose(r[name],value,atol=1e-12,equal_nan=True)
                    if name.endswith('_flank'):assert len(sequence)==r[name+'_bases']
                checks.append(dict(feature_file=path.name,variant=index.variant_key.iloc[i],window=width,passed=True))
    group=['program','method','target','rsid','ld_threshold','domain','exclusion','gc_definition','pool']
    assert len(summary)==384 and not summary.duplicated(group).any()
    assert not selected.duplicated(group+['control_ld']).any()
    assert selected.status.eq('observed_qc_passed').all()
    assert selected.loc[selected.pool.eq('qc_low_pip_le001'),'pip'].le(.01).all()
    assert selected.gc_difference.le(2/51+1e-12).all()
    assert selected.maf_difference.le(.02+1e-12).all()
    assert selected.binding_difference.le(.1+1e-12).all()
    assert np.isfinite(selected.pip).all()
    groups={key:g for key,g in selected.groupby(group)}
    for r in summary.itertuples():
        key=tuple(getattr(r,k) for k in group)
        g=groups.get(key,selected.iloc[:0]);assert len(g)==r.selected_ld and len(g)<=20
        if len(g):
            np.testing.assert_allclose(g.weight.sum(),1)
            if r.exclusion=='cross_chromosome': assert g.control_chrom.ne('chr'+r.target.split(':')[0]).all()
    assert len(loco)==4032
    robust=loco.groupby(group).agg(leaveout_count=('held_out_control_chromosome','nunique'),
        all_leaveouts_pass=('screen_pass','all'),minimum_leaveout_ld=('control_ld','min'),
        worst_leaveout_smd=('max_abs_smd','max')).reset_index()
    assert robust.leaveout_count.eq(21).all()
    combined=summary.merge(robust,on=group,how='left',validate='one_to_one')
    primary=combined.loc[combined.ld_threshold.eq('0.1') & combined.exclusion.eq('cross_chromosome')]
    save(primary,out/'primary_gc_comparison.tsv')
    save(primary.loc[primary.pool.eq('qc_low_pip_le001')],out/'primary_low_pip_gc_comparison.tsv')
    stable=combined.loc[combined.exclusion.eq('cross_chromosome')].groupby([c for c in group if c!='ld_threshold']).agg(
        ld_settings=('ld_threshold','nunique'),both_ld_pass=('background_screen_pass','all'),
        all_ld_and_leaveouts_pass=('all_leaveouts_pass','all'),minimum_controls=('control_ld','min'),
        maximum_smd=('max_abs_smd','max'),maximum_original_gc51_smd=('original_gc51_smd','max')).reset_index()
    save(stable,out/'gc_stability_across_ld.tsv')
    save(pd.DataFrame(checks),out/'scalar_gc_checks.tsv')
    write_json(out/'audit.json',dict(all_output_and_input_hashes_verified=True,scalar_checks=len(checks),
        selected_rows=len(selected),summary_rows=len(summary),leave_chromosome_rows=len(loco),
        method_qc_separation_and_calipers_passed=True,unknown_pip_used_as_zero=False,
        interpretation='Matching/robustness diagnostics only; alternative GC definitions not adopted as primary.'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    args=p.parse_args();main(args.root,args.out)
