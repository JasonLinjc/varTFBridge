#!/usr/bin/env python3
"""Audit completed shards, adjust full families and append evidence to old chains."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from eregulon_calibration_common import RUN, OLD, TRAITS, CELLS, METHODS, bh, read, sha


def main():
    programs=read(RUN/'base/programs.tsv')
    modules=read(RUN/'base/modules.tsv')
    results=[];sites=[];receipts=[];audit_tests=0
    for trait in TRAITS:
        for program in programs.itertuples():
            folder=RUN/'shards'/trait/f'shard{program.shard:02d}'/f'p{program.program_index:04d}'
            receipt=json.loads((folder/'COMPLETE.json').read_text())
            assert receipt['trait']==trait and receipt['human_program_id']==program.human_program_id
            for source,digest in receipt['signature'].items():
                assert sha(source)==digest, ('changed_source',source)
            out=folder/receipt['attempt']
            for name,digest in receipt['outputs'].items():
                assert sha(out/name)==digest
            s=read(out/'site_background.tsv.gz')
            assert len(s)==receipt['site_rows'] and s.human_program_id.eq(program.human_program_id).all()
            # Tail ranks are descriptive; independently reconstruct from saved counts.
            have=s.n_controls.gt(0)
            tail=pd.to_numeric(s.empirical_tail_rank,errors='coerce')
            np.testing.assert_allclose(tail[have],(s.loc[have,'tail_exceedances']+1)/(s.loc[have,'n_controls']+1))
            assert tail[~have].isna().all()
            sites.append(s)
            if receipt['program_tests']:
                r=read(out/'program_tests.tsv')
                assert len(r)==receipt['program_tests']
                draws=np.load(out/'null_draws.npz')
                contrib=read(out/'unit_contributions.tsv.gz')
                for row in r.itertuples():
                    ci=CELLS.index(row.cell);ei=('base_eRegulon','FOODIE_TF_extension').index(row.endpoint);mi=METHODS.index(row.method)
                    total=draws['total'][ci,ei,:,mi];largest=draws['largest'][ci,ei,:,mi]
                    ref=total[1:10000]
                    np.testing.assert_allclose(total[0],row.observed,atol=1e-12)
                    independent_p=(1+int((ref>=total[0]-1e-12).sum()))/10000
                    np.testing.assert_allclose(independent_p,row.p_raw_mc_for_audit,atol=1e-12)
                    independently_removed=(1+int(((ref-largest[1:10000]) >= total[0]-largest[0]-1e-12).sum()))/10000
                    np.testing.assert_allclose(independently_removed,row.p_remove_dominant_unit,atol=1e-12)
                    u=contrib.loc[contrib.cell.eq(row.cell)&contrib.method.eq(row.method)&contrib.endpoint.eq(row.endpoint)]
                    np.testing.assert_allclose(u.observed.sum(),row.observed,atol=1e-8)
                    assert int(u.observed.gt(0).sum())==row.contributing_units
                    assert row.biological_exchangeability_validated is False or not row.biological_exchangeability_validated
                    audit_tests+=1
                results.append(r)
            receipts.append(dict(trait=trait,program_index=program.program_index,tests=receipt['program_tests'],
                                 site_rows=receipt['site_rows'],score_comparisons=receipt['old_score_comparisons']))
    result=pd.concat(results,ignore_index=True)
    site=pd.concat(sites,ignore_index=True)
    keys=['trait','method','cell','human_program_id','endpoint']
    assert not result.duplicated(keys).any()
    expected=set()
    for m in modules.itertuples():
        if not m.tf_expressed_both_reps:
            continue
        for endpoint in ['base_eRegulon','FOODIE_TF_extension']:
            if endpoint=='base_eRegulon' and not m.base_edges:
                continue
            expected.update((t,method,m.cell,m.human_program_id,endpoint) for t in TRAITS for method in METHODS)
    assert set(map(tuple,result[keys].to_numpy()))==expected
    result['q_spatial_conditional']=np.nan
    result['family_size']=0
    for endpoint,g in result.groupby('endpoint'):
        values=pd.to_numeric(g.p_spatial_conditional,errors='coerce').fillna(1)
        q=bh(values)
        q[~g.calibration_status.eq('internal_mc_pass').to_numpy()]=np.nan
        result.loc[g.index,'q_spatial_conditional']=q
        result.loc[g.index,'family_size']=len(g)
    result['distributed_conditional_support']=(result.q_spatial_conditional.le(.05)
        & result.calibration_status.eq('internal_mc_pass') & result.contributing_units.ge(3)
        & pd.to_numeric(result.dominant_unit_share,errors='coerce').le(.5)
        & result.p_remove_dominant_unit.le(.05))
    result['claim']='conditional_spatial_diagnostic_not_causal_or_GWAS_enrichment'
    assert not site.duplicated(['trait','method','cell','variant_key','motif_id']).any()
    out=RUN/'results'
    out.mkdir(exist_ok=False)
    (out/'summary').mkdir()
    result.to_csv(out/'program_tests.tsv.gz',sep='\t',index=False)
    site.to_csv(out/'site_background.tsv.gz',sep='\t',index=False)
    old=read(OLD/'chains/all_candidate_chains.tsv.gz')
    chain=old.copy()
    chain['eRegulon_id']=chain.cell+'|'+chain.human_program_id
    edge_keys=['footprint_id','human_program_id','target_gene_id','target_tss','element_start','element_end']
    membership=set()
    for cell in CELLS:
        edges=read(RUN/'base'/f'{cell}.base_edges.tsv.gz')
        reference=read(OLD/'scaffold'/f'{cell}.reference_network.tsv.gz')
        assert set(map(tuple,edges[edge_keys].to_numpy()))<=set(map(tuple,reference[edge_keys].to_numpy()))
        assert (pd.to_numeric(edges.human_tf_tpm_rep1)>=1).all() and (pd.to_numeric(edges.human_tf_tpm_rep2)>=1).all()
        assert edges.target_expressed_both_reps.all()
        membership.update((cell,)+x for x in map(tuple,edges[edge_keys].to_numpy()))
    chain['base_edge_member']=[(row.cell,)+tuple(getattr(row,k) for k in edge_keys) in membership for row in chain.itertuples()]
    assert chain.loc[chain.base_edge_member,'reference_supported'].all()
    long=chain.assign(trait=chain.traits.str.split(';')).explode('trait')
    long=long.merge(pd.DataFrame({'method':METHODS}),how='cross')
    genetic=read(OLD/'evidence/selected_trait_variant_cell.tsv.gz')
    long=long.merge(genetic[['trait','cell','variant_key','finemap_eligible_pip','gctb_eligible_pip']],
                    on=['trait','cell','variant_key'],how='left',validate='many_to_one')
    long['method_pip']=np.where(long.method.eq('FINEMAP'),long.finemap_eligible_pip,long.gctb_eligible_pip)
    long['is_program_target']=pd.to_numeric(long.method_pip,errors='coerce').ge(.1)&long.ref.str.len().eq(1)&long.alt.str.len().eq(1)
    join=['trait','method','cell','variant_key']
    site_columns=join+['motif_id','n_controls','empirical_tail_rank','background_status','background_mean',
                       'observed_minus_background','background_stability','binding_only_n','binding_only_tail_rank']
    site_join=site[site_columns].rename(columns={'motif_id':'selected_motif_id',**{c:'site_'+c for c in site_columns if c not in join+['motif_id']}})
    long=long.merge(site_join,on=join+['selected_motif_id'],how='left',validate='many_to_one')
    expected_sites=long.is_program_target&long.selected_motif_id.ne('')
    assert long.loc[expected_sites,'site_n_controls'].notna().all(), 'Missing exact motif background'
    long['site_calibration_available']=long.site_n_controls.notna()
    for endpoint,prefix in [('base_eRegulon','base_context_'),('FOODIE_TF_extension','extension_')]:
        r=result.loc[result.endpoint.eq(endpoint)].copy()
        j=['trait','method','cell','human_program_id']
        cols=['p_spatial_conditional','q_spatial_conditional','calibration_status','contributing_units',
              'dominant_unit_share','p_remove_dominant_unit','distributed_conditional_support']
        r=r[j+cols].rename(columns={c:prefix+c for c in cols})
        long=long.merge(r,on=j,how='left',validate='many_to_one')
    long['base_test_applies_to_chain']=long.base_edge_member&long.is_program_target
    focus=read(RUN/'base/sldsc_focus.tsv')
    focus=focus.loc[focus.annotation.eq('FPraw')].rename(columns={'network_trait':'trait_join'})
    slcols=['trait_join','cell','Enrichment','Enrichment_std_error','Coefficient','Coefficient_std_error',
            'Coefficient_z-score','coefficient_p_two_sided','coefficient_q_87_tests','results_path']
    sl=focus[slcols].rename(columns={'trait_join':'trait',**{c:'sldsc_'+c for c in slcols if c not in ['trait_join','cell']}})
    long=long.merge(sl,on=['trait','cell'],how='left',validate='many_to_one')
    assert long.sldsc_results_path.notna().all()
    assert not long.duplicated(['chain_id','trait','method']).any()
    long.to_csv(out/'chain_evidence_by_trait_method.tsv.gz',sep='\t',index=False)
    aggregate=long.groupby('chain_id').agg(site_records_available=('site_calibration_available','sum'),
                  tested_trait_method_records=('is_program_target','sum'),
                  base_test_applicable_records=('base_test_applies_to_chain','sum')).reset_index()
    chain=chain.merge(aggregate,on='chain_id',how='left',validate='one_to_one')
    assert len(chain)==len(old) and chain.chain_id.is_unique
    # Original chain fields and AI/tier assignments must be byte-semantically unchanged.
    pd.testing.assert_frame_equal(chain[old.columns].set_index('chain_id').sort_index(),old.set_index('chain_id').sort_index())
    chain.to_csv(out/'chains_with_calibration_index.tsv.gz',sep='\t',index=False)
    overlay=long.loc[long.is_program_target].groupby(['trait','method','cell','human_program_id']).agg(
        chain_variants=('variant_key','nunique'),genes=('target_gene_id','nunique'),
        base_member_chain_rows=('base_edge_member','sum')).reset_index()
    layered=result.merge(modules,on=['cell','human_program_id','human_tf_symbols'],how='left',validate='many_to_one',suffixes=('','_module'))
    layered=layered.merge(overlay,on=['trait','method','cell','human_program_id'],how='left',validate='many_to_one')
    layered=layered.merge(sl,on=['trait','cell'],how='left',validate='many_to_one')
    layered.to_csv(out/'eregulon_layered_evidence.tsv.gz',sep='\t',index=False)
    summary=dict(status='completed_independent_audit_passed',program_trait_checkpoints=len(receipts),
                 base_counts=read(RUN/'base/base_counts.tsv').to_dict('records'),
                 tests=len(result),families=result.groupby('endpoint').size().to_dict(),
                 calibration_status=result.calibration_status.value_counts().to_dict(),
                 conditional_q_le05=int(result.q_spatial_conditional.le(.05).sum()),
                 distributed_conditional_support=int(result.distributed_conditional_support.sum()),
                 site_rows=len(site),site_background_status=site.background_status.value_counts().to_dict(),
                 chains_preserved=len(chain),chain_trait_method_rows=len(long),
                 exact_site_records=int(long.site_calibration_available.sum()),
                 old_score_comparisons=sum(r['score_comparisons'] for r in receipts),
                 independent_draw_audits=audit_tests,sldsc_rows=174,
                 biological_exchangeability_validated=False)
    (out/'summary/summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    result.groupby(['endpoint','trait','method','cell']).agg(tests=('human_program_id','size'),
        conditional_q_le05=('q_spatial_conditional',lambda x:int((x<=.05).sum())),
        distributed_support=('distributed_conditional_support','sum')).reset_index().to_csv(out/'summary/test_counts.tsv',sep='\t',index=False)
    long.groupby(['cell','priority','site_background_status'],dropna=False).agg(
        chain_trait_method_records=('chain_id','size'),variants=('variant_key','nunique')).reset_index().to_csv(out/'summary/chain_background_coverage.tsv',sep='\t',index=False)
    top=result.sort_values(['q_spatial_conditional','p_raw_mc_for_audit','human_program_id'],na_position='last').groupby(['trait','cell','endpoint']).head(10)
    top.to_csv(out/'summary/top_programs_bounded.tsv',sep='\t',index=False)
    pd.DataFrame(receipts).to_csv(out/'summary/checkpoint_audit.tsv',sep='\t',index=False)
    read(RUN/'base/sldsc_focus.tsv').to_csv(out/'summary/sldsc_focus.tsv',sep='\t',index=False)
    print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':
    main()
