#!/usr/bin/env python3
"""Independent contract checks of the new feasibility output, no new inference."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd

BASE=Path('/__vartfbridge__/work/varTFBridge')
OLD=BASE/'foodie_mch_allqc_ld_calibration_20261025'
NETWORK=BASE/'foodie_eregulon_calibration_20261021/base'
PILOT=['TAL1::GATA1','KLF10','ZKSCAN5','ZNF142']


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()


def read(path, **kwargs):
    try:return pd.read_csv(path,sep='\t',keep_default_na=False,na_values=[''],**kwargs)
    except pd.errors.EmptyDataError:return pd.DataFrame()


def main(root):
    receipt=json.loads((root/'COMPLETE.json').read_text())
    for p,h in receipt['outputs'].items():assert sha(root/p)==h,p
    metadata=json.loads((root/'summary.json').read_text())
    for p,h in metadata['inputs'].items():assert sha(p)==h,p
    network=read(root/'network_feasibility.tsv.gz',dtype={'ld_threshold':str})
    counts=read(root/'network_target_control_counts.tsv.gz',dtype={'ld_threshold':str})
    pairs=read(root/'network_allocated_pairs.tsv.gz',dtype={'ld_threshold':str})
    keys=['program','method','ld_threshold','unit','matching']
    assert len(network)==4512 and not network.duplicated(keys).any()
    target_groups={k:g for k,g in counts.groupby(keys)}
    for row in network.itertuples():
        key=tuple(getattr(row,c) for c in keys)
        g=target_groups.get(key)
        if g is None:
            assert row.target_units==0
            continue
        assert len(g)==row.target_units
        assert g.target_ld.nunique()==row.target_ld
        for n in [1,5,10]:
            np.testing.assert_allclose(g.control_ld.ge(n).mean(),getattr(row,f'target_fraction_{n}ld'))
    pass_expected=(network.target_ld.ge(3)&network.target_fraction_5ld.ge(.8)
                   &network.mass_fraction_5ld.ge(.8)&network.max_abs_smd_allocated_subset.le(.2))
    np.testing.assert_array_equal(pass_expected,network.screen_pass)
    allocations=0
    for key,g in pairs.groupby(keys):
        program,method,threshold,kind,setting=key
        table=read(root/f'{method}_r2{threshold}_{kind}_units.tsv.gz').set_index('unit_id')
        assert g.target_ld.is_unique and g.control_ld.is_unique
        forbidden=set(target_groups[key].target_ld)
        assert not set(g.control_ld)&forbidden
        a,b=table.loc[g.target],table.loc[g.control]
        ratios=['length','n_snps','n_genes','n_fp']+(['n_cre'] if kind=='LD' else [])
        for c in ratios:
            ratio=a[c].to_numpy()/b[c].to_numpy()
            assert np.all((ratio>=.5-1e-12)&(ratio<=2+1e-12))
        np.testing.assert_array_equal(a.promoter,b.promoter)
        for c,limit in [('gc',.05),('maf',.05),('coverage',.2)]+(
                [('re2g_max',.2),('gene_logexpr',1.)] if setting=='link_context' else []):
            assert (np.abs(a[c].to_numpy()-b[c].to_numpy())<=limit+1e-12).all(),c
        allocations+=len(g)
    data=read(OLD/'prepared/accessible_variants.tsv.gz',dtype={'hg38_chrom':str}).set_index('variant_key')
    for method in ['FINEMAP','GCTB']:
        assert data[method+'_eligible_pip'].notna().equals(data[method+'_qc_eligible'])
    excluded=set()
    if metadata.get('exclude_coding',False):
        excluded=set(read(root/'excluded_coding_snvs.tsv.gz').variant_key)
        assert len(excluded)==metadata['coding_excluded']
    motifs=read(root/'motif_event_feasibility.tsv',dtype={'ld_threshold':str})
    matches=read(root/'motif_all_matches.tsv.gz',dtype={'ld_threshold':str})
    selected=read(root/'motif_ld_equal_selected.tsv.gz',dtype={'ld_threshold':str})
    modules=read(NETWORK/'modules.tsv')
    matchgroups={k:g for k,g in matches.groupby(['program','method','ld_threshold','pool','target'])} if len(matches) else {}
    all_matches=0
    for program,group in motifs.groupby('program'):
        index=int(modules.loc[modules.cell.eq('K562')&modules.human_tf_symbols.eq(program),'program_index'].iloc[0])
        folder=OLD/'shards'/f'p{index:04d}'
        rec=json.loads((folder/'COMPLETE.json').read_text())
        score=read(folder/rec['attempt']/'program_scores.tsv.gz').set_index('variant_key')
        for row in group.itertuples():
            key=(program,row.method,row.ld_threshold,row.pool,row.target)
            g=matchgroups.get(key,pd.DataFrame())
            assert len(g)==row.controls
            assert data.loc[row.target,row.method+'_qc_eligible']
            assert data.loc[row.target,row.method+'_eligible_pip']>=.1
            assert row.target not in excluded
            if not len(g):continue
            assert g.control.nunique()==len(g)
            assert not set(g.control)&excluded
            assert g.control_ld.nunique()==row.control_ld
            other_targets=group.loc[group.method.eq(row.method)&group.ld_threshold.eq(row.ld_threshold),'target']
            target_ld=set(data.loc[other_targets,'locus_unit_r2_'+row.ld_threshold])
            assert not set(g.control_ld)&target_ld
            c=data.loc[g.control]
            assert c[row.method+'_qc_eligible'].all()
            assert c.K562_accessible.all() and not c.oversized.any()
            np.testing.assert_allclose(c[row.method+'_eligible_pip'],g.control_pip)
            if row.pool=='qc_low_pip_le001':assert c[row.method+'_eligible_pip'].le(.01).all()
            assert (np.abs(c.maf-data.loc[row.target,'maf'])<=.02+1e-12).all()
            assert (np.abs(c.gc51-data.loc[row.target,'gc51'])<=2/51+1e-12).all()
            assert score.loc[g.control,'selected_motif_id'].eq(score.loc[row.target,'selected_motif_id']).all()
            assert (np.abs(score.loc[g.control,'binding_fraction']-score.loc[row.target,'binding_fraction'])<=.1+1e-12).all()
            all_matches+=len(g)
    assert all_matches==len(matches)
    if len(selected):
        for _,g in selected.groupby(['program','method','ld_threshold','pool','target']):
            assert g.control_ld.is_unique and len(g)<=20
            np.testing.assert_allclose(g.weight,1/len(g));np.testing.assert_allclose(g.weight.sum(),1)
    # Report ALL planned pilot combinations, including no-target combinations.
    grid=pd.MultiIndex.from_product([PILOT,['FINEMAP','GCTB'],['0.1','0.2'],
            ['qc_observed','qc_low_pip_le001']],names=['program','method','ld_threshold','pool'])
    summary=motifs.groupby(list(grid.names)).agg(events=('target','size'),
        targets=('target','nunique'),targets_ge5_control_ld=('control_ld',lambda x:int(x.ge(5).sum())),
        screen_pass=('screen_pass','sum')).reindex(grid,fill_value=0).reset_index()
    out=root.parent/'audit'
    out.mkdir(exist_ok=False)
    summary.to_csv(out/'motif_complete_grid.tsv',sep='\t',index=False)
    reuse=[]
    if len(selected):
        for key,g in selected.groupby(['program','method','ld_threshold','pool']):
            reuse.append(dict(zip(['program','method','ld_threshold','pool'],key),
                target_events=g.target.nunique(),unique_control_snps=g.control.nunique(),
                unique_control_ld=g.control_ld.nunique(),max_targets_reusing_one_snp=int(g.groupby('control').target.nunique().max()),
                max_targets_reusing_one_ld=int(g.groupby('control_ld').target.nunique().max())))
    pd.DataFrame(reuse).to_csv(out/'motif_control_reuse.tsv',sep='\t',index=False)
    # Summaries of provisional network screening; passing is not valid enrichment.
    primary=network.loc[network.ld_threshold.eq('0.1')&network.matching.eq('structural')]
    result=dict(status='audit_passed',network_rows=len(network),allocated_pairs_checked=allocations,
        motif_events=len(motifs),motif_matches_checked=all_matches,
        all_planned_motif_combinations=len(summary),zero_target_combinations=int(summary.events.eq(0).sum()),
        primary_network_screens=primary.groupby(['unit','method']).agg(
            tests=('program','size'),pass_count=('screen_pass','sum')).reset_index().to_dict('records'),
        source_inputs_unchanged=True,missing_pips_imputed=False,
        exclude_coding=metadata.get('exclude_coding',False),coding_excluded=len(excluded),
        scope='K562 MCH ordinary accessible regional SNVs, feasibility only; no P values')
    (out/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    (out/'COMPLETE.json').write_text(json.dumps({p.name:sha(p) for p in out.iterdir() if p.is_file()},indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,required=True)
    main(parser.parse_args().results)
