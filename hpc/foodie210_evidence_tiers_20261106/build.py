"""Preserving, dimension-specific manuscript evidence integration on HPC."""
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

B = Path('/__vartfbridge__/work/varTFBridge')
R = B/'foodie210_evidence_tiers_20261106'
A = B/'agent_chorus210_20261106/latest_main_7f0698e'
V = B/'rs10133795_chain_comparison_20261106'
SOURCES = {}
VALIDATION = {}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read(p):
    SOURCES[str(p)] = sha(p)
    return pd.read_csv(p, sep='\t', dtype=str, keep_default_na=False)


def js(p):
    SOURCES[str(p)] = sha(p)
    return json.loads(Path(p).read_text())


def truth(v):
    return str(v).lower() in ['true','1','1.0']


def num(v):
    try:
        return float(v) if str(v).strip() else np.nan
    except (ValueError, TypeError):
        return np.nan


def joined(values):
    return ';'.join(sorted({str(x) for x in values if str(x)}))


def write(d, p):
    d.to_csv(p, sep='\t', index=False)


def preserve(old, new, path, keys):
    assert len(old)==len(new) and not old.duplicated(keys).any()
    assert old.equals(new[old.columns])
    write(new,path)
    reread=pd.read_csv(path,sep='\t',dtype=str,keep_default_na=False)
    assert old.equals(reread[old.columns])
    VALIDATION[path.name]=dict(rows=len(old),original_columns=len(old.columns),
        added_columns=len(new.columns)-len(old.columns),keys=keys,exact_preservation=True)


def genetic_state(row):
    if row['audit_stability'] in ['unstable','unstable_or_cap_saturated']:
        return 'sensitivity_failed_or_saturated'
    if truth(row['audit_stable_support']):
        return 'sensitivity_supported_scoped'
    if truth(row['audit_usable']):
        return 'basic_screen_only_independent_review_pending'
    return 'not_usable_under_existing_QC'


def main():
    for n in ['small','evidence','metadata']:
        (R/n).mkdir(exist_ok=False)
    old=read(A/'small/all210_evidence_overlay.tsv')
    gen=read(A/'evidence/all14_genetic_overlay.tsv.gz')
    chain=read(A/'evidence/all_component_chain_overlay.tsv.gz')
    links=read(A/'evidence/re2g_links.tsv.gz')
    lit=read(R/'workflow/literature_edge_ledger_frozen.tsv')
    prior=read(V/'reports/comparison/candidate_chain_overlay.tsv')
    audit=js(V/'ld_audit/SUMMARY.json')
    manifest=js(B/'foodie_erythroid14_projection_20261022/results/input_manifest.json')
    panel={Path(p).parent.name for p in manifest if p.endswith('/variant_network_projection.tsv.gz')}
    assert len(old)==210 and len(gen)==1984 and len(chain)==1450
    assert len(panel)==14 and set(gen.trait)==panel
    assert set(gen.variant_key)==set(old.variant_key)
    assert not old.variant_key.duplicated().any() and not gen.duplicated(['variant_key','trait','locus_id']).any()
    # Read completed, source-specific sensitivity receipts, never pooled across traits.
    for p in set(gen.loc[gen.audit_source.ne(''),'audit_source']):
        assert Path(p).exists(),p
        SOURCES[p]=sha(p)
    for name in ['GENETIC_VALIDATION.json','CRE_VALIDATION.json','AI_VALIDATION.json','VERSION.json']:
        js(A/'metadata'/name)
    assert audit['representation_and_native_LD_audit_pass'] and audit['trait']=='MRV'
    gout=gen.copy()
    gout['current_genetic_review']=gen.apply(genetic_state,axis=1)
    gout['current_representation_review']=gen.audit_representation
    gout['current_representation_source']=gen.audit_source
    take=gen.rsid.eq('rs10133795') & gen.trait.eq('MRV')
    assert take.sum()==1
    gout.loc[take,'current_representation_review']='all_6271_native_signed_LD_and_raw_GWAS_verified;not_global_model_fit_clearance'
    gout.loc[take,'current_representation_source']=str(V/'ld_audit/SUMMARY.json')
    preserve(gen,gout,R/'evidence/all14_genetic_tier_overlay.tsv.gz',['variant_key','trait','locus_id'])
    out=old.copy()
    added=[]
    # Use the already frozen selected trait; expose every other trait's failure explicitly.
    for row in old.to_dict('records'):
        key=row['variant_key']; rs=row['rsid']
        gg=gout[gout.variant_key.eq(key)]
        sg=gg[gg.trait.eq(row['selected_trait'])]
        assert len(sg)==1,(rs,row['selected_trait'])
        sg=sg.iloc[0]
        cc=chain[chain.variant_key.eq(key)]
        qualified=cc.loc[cc.TF_FP_CRE_gene_gate.map(truth).astype(bool)]
        pp=cc.drop_duplicates(['tf_gene_id','target_gene_id'])
        pp=pp[pp.p.map(num).notna()]
        sig=pp[pp.q_expanded_K562_family.map(num).le(.05)]
        qsig=qualified[qualified.q_expanded_K562_family.map(num).le(.05)].drop_duplicates(['tf_gene_id','target_gene_id'])
        ll=links[links.variant_key.eq(key)]
        matched=qualified.loc[qualified.component_chip_peak.map(truth).astype(bool)]
        lower=num(row['selected_audit_pip_min'])
        pstrength=('missing_or_QC_withheld' if not np.isfinite(lower) else
                   'PIP_ge_0.9' if lower>=.9 else 'PIP_0.5_to_0.9' if lower>=.5 else
                   'PIP_0.1_to_0.5' if lower>=.1 else 'PIP_lt_0.1')
        ai=('not_measured_non_SNV' if not truth(row['chorus_completed']) else
            'primary_context_gate' if truth(row['chorus_primary_gate']) else
            'secondary_context_gate_only' if truth(row['chorus_secondary_gate']) else
            'measured_joint_gate_not_met')
        failed=gg[gg.current_genetic_review.eq('sensitivity_failed_or_saturated')]
        measured=gg[gg.audit_stability.ne('not_independently_tested')]
        unsupported=gg[gg.current_genetic_review.eq('not_usable_under_existing_QC')]
        unavailable=sorted(panel-set(gg.trait))
        lrows=lit[lit.rsid.eq(rs)]
        lstatus=('published_same_variant_binding_reporter_reference' if rs=='rs187500777' else
                 'bounded_prior_literature_ledger_available' if len(lrows) else 'not_systematically_reviewed_in_frozen_ledger')
        gaps=[]
        if row['scope_state']!='in_scope':gaps.append('scope:'+row['scope_state'])
        if sg.current_genetic_review!='sensitivity_supported_scoped':gaps.append('selected_trait:'+sg.current_genetic_review)
        if 'regional_LD_GWAS_review_not_complete' in sg.current_representation_review:gaps.append('regional_LD_GWAS_audit_pending')
        if len(failed):gaps.append('other_trait_sensitivity_failed:'+joined(failed.trait))
        if ai!='primary_context_gate':gaps.append('AI:'+ai)
        if truth(row['chorus_cross_endpoint_discordance']):gaps.append('AI_endpoints_differ_no_gene_expression_inference')
        if not truth(row['chorus_legacy_comparison_pass']) and truth(row['chorus_completed']):gaps.append('strict_legacy_numeric_flag_retained')
        if not len(qualified):gaps.append('no_current_qualified_TF_FP_gene_chain')
        elif not len(matched) and rs!='rs187500777':gaps.append('matching_TF_regional_occupancy_not_supported_in_selected_peak_panel')
        if qualified.tf_component.nunique()>1:gaps.append('TF_identity_competition')
        if ll.gene_id.nunique()>1:gaps.append('multiple_predicted_target_genes')
        if not len(qsig):gaps.append('no_q_le_005_exact_pair_support_among_qualified_chains')
        if truth(row['UTR_overlap']) or row['splice_flags']:gaps.append('RNA_UTR_or_splice_alternative')
        if not truth(row['OT_scope_gene_strong_coloc_explicit_erythroid_or_K562']):gaps.append('no_explicit_erythroid_K562_coloc_in_cached_returns')
        gaps.append('variant_mediated_TF_gene_trait_chain_not_established')
        added.append(dict(current_genetic_review=sg.current_genetic_review,
            current_representation_review=sg.current_representation_review,
            current_representation_source=sg.current_representation_source,
            current_PIP_strength=pstrength,current_AI_evidence=ai,
            current_tier=row['new_chain_tier'],
            current_chain_coverage=('qualified_chain_present' if len(qualified) else 'chain_rows_but_gate_not_met' if len(cc) else 'no_component_chain_rows'),
            current_eligible_chain_rows=len(qualified),current_component_chain_rows=len(cc),
            current_TF_occupancy=('matched_component_regional_ChIP' if len(matched) else 'published_cJun_regional_ChIP_EMSA' if rs=='rs187500777' else 'no_matching_support_in_selected_panel' if len(qualified) else 'no_qualified_chain'),
            current_occupied_TFs=joined(matched.tf_component),
            current_all_motif_TF_competitors=joined(cc.tf_component),
            current_all_rE2G_targets=joined(ll.gene),
            current_expressed_rE2G_targets=joined(ll.loc[ll.expressed_both.map(truth).astype(bool)].gene),
            current_gene_assignment='predicted_links_competitors_retained' if len(ll) else 'no_released_link',
            current_Perturbseq_measured_pairs=len(pp),current_Perturbseq_significant_pairs=len(sig),
            current_Perturbseq_qualified_significant_pairs=len(qsig),
            current_Perturbseq_significant_relationships=';'.join(sorted(set(sig.tf_component+'->'+sig.gene))),
            current_Perturbseq_min_q=pp.q_expanded_K562_family.map(num).min() if len(pp) else '',
            current_literature_status=lstatus,current_literature_source_urls=joined(lrows.source_url),
            current_genetic_record_traits=joined(gg.trait),current_missing_genetic_record_traits=';'.join(unavailable),
            current_sensitivity_reviewed_traits=joined(measured.trait),current_sensitivity_failed_traits=joined(failed.trait),
            current_other_QC_unusable_traits=joined(unsupported.trait),
            current_GCTB_warning_traits=joined(gg[gg.gctb_rhat_flag.map(truth)|gg.gctb_skeptical.map(truth)|gg.gctb_rhat_missing_or_nonfinite.map(truth)].trait),
            current_key_gaps=';'.join(gaps),current_representative_role='not_selected'))
    extra=pd.DataFrame(added)
    assert not set(extra.columns)&set(out.columns)
    out=pd.concat([out,extra],axis=1)
    roles={'rs144204502':'main_computational_candidate','rs10133795':'main_computational_candidate',
           'rs187500777':'main_published_functional_reference','rs34651':'supplement_AI_context_contrast',
           'rs529511141':'supplement_genetic_QC_contrast','rs11122174':'reserve_stability_occupancy_pending'}
    out['current_representative_role']=out.rsid.map(roles).fillna('not_selected')
    preserve(old,out,R/'small/all210_preserved_evidence_tiers.tsv',['variant_key'])
    compact=['rsid','variant_key','scope_state','raw_FP_ids','selected_trait','selected_finemap_pip',
             'selected_audit_pip_min','selected_audit_pip_max','selected_gctb_PIP','selected_gctb_rhat_flag']
    compact+=list(extra.columns)+['chorus_cross_endpoint_discordance','DNASE_primary_effect','ATAC_primary_effect','legnet_primary_effect','UTR_overlap','OT_scope_gene_strong_coloc_explicit_erythroid_or_K562']
    write(out[compact],R/'small/all210_readable_summary.tsv')
    cout=chain.copy()
    newcols=[x for x in prior if x.startswith('audit_20261106_')]
    ckeys=['variant_key','footprint_id','motif_id','tf_component','element','gene_id']
    cout=cout.merge(prior[ckeys+newcols],on=ckeys,how='left',validate='one_to_one',sort=False).fillna('')
    assert len(cout)==len(chain)
    cout=cout.merge(out[['variant_key','current_genetic_review','current_representation_review','current_representative_role']],on='variant_key',how='left',validate='many_to_one',sort=False)
    cout['current_exact_pair_support']=np.where(cout.q_expanded_K562_family.map(num).le(.05),'measured_q_le_005',np.where(cout.p.map(num).notna(),'measured_not_q_le_005','not_measured'))
    cout['current_binding_scope']='motif_hypothesis_not_allelic_occupancy'
    cout.loc[cout.component_chip_peak.map(truth),'current_binding_scope']='regional_occupancy_not_allelic_occupancy'
    cout.loc[cout.rsid.eq('rs187500777') & cout.tf_component.eq('JUN'),'current_binding_scope']='published_cJun_EMSA_supershift_and_regional_ChIP;not_endogenous_allelic_ChIP'
    cout.loc[cout.rsid.eq('rs187500777') & cout.tf_component.eq('MAFK'),'current_binding_scope']='MAFK_KD_total_effect;published_supershift_not_observed;not_variant_mechanism_validation'
    preserve(chain,cout,R/'evidence/all1450_chain_tier_overlay.tsv.gz',ckeys)
    write(lit[lit.rsid.isin(old.rsid)],R/'small/frozen_literature_edge_ledger.tsv')
    write(cout[cout.current_exact_pair_support.eq('measured_q_le_005')].drop_duplicates(['variant_key','tf_gene_id','target_gene_id'])[['rsid','variant_key','tf_component','gene','q_expanded_K562_family','selected_trait','selected_audit_pip_min','current_genetic_review','component_chip_peak','current_binding_scope','chorus_primary_gate']],R/'small/significant_exact_TF_gene_pairs.tsv')
    cases=read(R/'workflow/representative_cases.tsv')
    assert len(cases)==5 and set(cases.rsid)<=set(out.rsid)
    cs=out[['rsid','variant_key','selected_trait','selected_audit_pip_min','selected_audit_pip_max','current_genetic_review','current_AI_evidence','current_sensitivity_failed_traits','current_all_motif_TF_competitors','current_all_rE2G_targets']]
    write(cases.merge(cs,on='rsid',validate='one_to_one'),R/'small/representative_cases.tsv')
    write(out[out.rsid.isin(roles)].loc[:,compact],R/'small/representatives_plus_reserve.tsv')
    # Human-readable per-trait coverage; not 210 independent loci or discoveries.
    coverage=gout.groupby('trait').agg(records=('variant_key','size'),unique_variants=('variant_key','nunique')).reset_index()
    write(coverage,R/'small/trait_coverage.tsv')
    counts={c:out[c].fillna('missing').value_counts().to_dict() for c in ['scope_state','current_tier','current_genetic_review','current_PIP_strength','current_AI_evidence','current_chain_coverage','current_TF_occupancy','current_literature_status']}
    counts.update(variants=210,trait_records=1984,component_chain_rows=1450,traits=sorted(panel),
        significant_unique_variant_TF_gene_pairs=int(out.current_Perturbseq_significant_pairs.sum()),
        variants_with_significant_pair=int(out.current_Perturbseq_significant_pairs.gt(0).sum()),
        main_cases=3,supplement_contrasts=2,reserve=1,
        original_QC_preserved=True,new_fits=False,new_inference=False,new_experiments=False,
        snapshot='2026-11-06',job_id=os.environ.get('SLURM_JOB_ID'))
    (R/'small/SUMMARY.json').write_text(json.dumps(counts,indent=2)+'\n')
    # Detect silent updates during processing.
    for p,h in SOURCES.items():assert sha(p)==h,p
    (R/'metadata/SOURCE_MANIFEST.json').write_text(json.dumps(SOURCES,indent=2)+'\n')
    (R/'metadata/PRESERVATION_VALIDATION.json').write_text(json.dumps(VALIDATION,indent=2)+'\n')
    (R/'metadata/OUTPUT_SHA256.json').write_text(json.dumps({str(p.relative_to(R)):sha(p) for folder in ['small','evidence'] for p in sorted((R/folder).iterdir())},indent=2)+'\n')
    print(json.dumps(counts,indent=2),flush=True)


if __name__=='__main__':
    main()
