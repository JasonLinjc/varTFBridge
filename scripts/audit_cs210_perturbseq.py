"""Audit all 210 frozen FOODIE candidates against pair-specific K562 perturbations."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
import map_ota_perturbseq_support as helper

B = Path('/__vartfbridge__/work/varTFBridge')
P = B/'cs_210_uniform_scope_20261105'
EXT = B/'foodie_ota_perturbseq_20261025'
PAIR = ['tf_gene_id','target_gene_id']


def read(p):
    return pd.read_csv(p,sep='\t',keep_default_na=False)


def write(p,f):
    f.to_csv(p,sep='\t',index=False,na_rep='')


def save(p,d):
    p.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')


def main(root):
    for folder in ['evidence','small']:
        (root/folder).mkdir(exist_ok=False)
    source_paths=[P/'small/all_210_evidence.tsv',P/'outputs/primary_scores.tsv.gz',
        P/'evidence/TF_FP_gene_chains.tsv.gz',P/'evidence/all14_original_genetics.tsv.gz',
        EXT/'gene_pair_support/unique_candidate_TF_target_perturbations.tsv.gz',
        B/'foodie_three_cell_projection_20261021/results_v2/identity/motif_identity.tsv',
        B/'foodie_erythroid14_projection_20261022/input_audit/locus_artifact_qc.tsv']
    hashes={str(p):helper.sha(p) for p in source_paths}
    helper.verify_extraction(EXT,'gene_level_members')
    for name,digest in json.loads((EXT/'gene_pair_support/COMPLETE.json').read_text()).items():
        assert helper.sha(EXT/'gene_pair_support'/name)==digest
    universe=read(source_paths[0]);assert len(universe)==210 and universe.variant_key.is_unique
    primary=read(source_paths[1]);chains=read(source_paths[2])
    identity=read(source_paths[5]).set_index('motif_id')
    _,by_id,_=helper.identifiers(EXT/'resources/raw')
    parts=[]
    # Expand composite motifs but keep their identities and geometry intact.
    for n,r in enumerate(chains.to_dict('records')):
        meta=identity.loc[r['motif_id']]
        assert meta.identity_status=='resolved'
        symbols=meta.human_tf_symbols.split('::');ids=meta.human_ensembl_ids.split(';')
        assert len(symbols)==len(ids) and r['TF']==meta.human_tf_symbols
        for sym,gid in zip(symbols,ids):
            gid=gid.split('.')[0];target=str(r['gene_id']).split('.')[0]
            parts.append(dict(**r,chain_row=n,tf_component=sym,tf_gene_id=gid,target_gene_id=target,
                tf_matrix_symbol=by_id.get(gid,''),target_matrix_symbol=by_id.get(target,''),
                motif_identity_basis=meta.identity_basis,composite_components=len(ids)))
    comp=pd.DataFrame(parts)
    pairs=comp[PAIR+['tf_matrix_symbol','target_matrix_symbol']].drop_duplicates()
    assert not pairs.duplicated(PAIR).any()
    # Query all represented pairs before AI/PIP/scope selection. Targets with
    # low expression remain in the family; eligibility is evaluated afterward.
    raw=EXT/'resources/raw/data/Perturbseq/geneLevel/K562GW'
    header=pd.read_csv(raw/'limma_P_sum.txt',sep='\t',nrows=0).columns.tolist()
    assert header==pd.read_csv(raw/'limma_logFC_sum.txt',sep='\t',nrows=0).columns.tolist()
    wanted=['GENE']+sorted(set(pairs.tf_matrix_symbol)&set(header[1:]))
    matrices={}
    for key,name in [('p','limma_P_sum.txt'),('beta','limma_logFC_sum.txt')]:
        f=pd.read_csv(raw/name,sep='\t',usecols=wanted,index_col=0)
        f.index=f.index.astype(str).str.replace(r'\.\d+$','',regex=True)
        assert f.index.is_unique
        matrices[key]=f.apply(pd.to_numeric,errors='coerce')
    assert matrices['p'].index.equals(matrices['beta'].index)
    records=[]
    for r in pairs.itertuples(index=False):
        target=r.target_gene_id if r.target_gene_id in matrices['p'].index else r.target_matrix_symbol
        measured=r.tf_matrix_symbol in matrices['p'].columns and target in matrices['p'].index
        p=float(matrices['p'].at[target,r.tf_matrix_symbol]) if measured else np.nan
        beta=float(matrices['beta'].at[target,r.tf_matrix_symbol]) if measured else np.nan
        available=measured and np.isfinite(p) and np.isfinite(beta)
        if available:assert 0<=p<=1
        reason=('measured' if available else 'nonfinite_value' if measured else
                'TF_identifier_unresolved' if not r.tf_matrix_symbol else
                'TF_not_perturbed' if r.tf_matrix_symbol not in matrices['p'].columns else 'target_not_measured')
        records.append(dict(tf_gene_id=r.tf_gene_id,target_gene_id=r.target_gene_id,
            tf_matrix_symbol=r.tf_matrix_symbol,target_matrix_symbol=r.target_matrix_symbol,
            measured=available,measurement_status=reason,p=p,knockdown_log2FC=beta,
            self_knockdown=r.tf_gene_id==r.target_gene_id))
    pairs=pd.DataFrame(records)
    pairs['q_all210_pairs']=helper.bh(pairs.p)
    assert np.allclose(pairs.loc[pairs.measured,'q_all210_pairs'],false_discovery_control(pairs.loc[pairs.measured,'p']),rtol=1e-10,atol=1e-14)
    old=read(source_paths[4]).rename(columns={'gene_id':'tf_gene_id'})
    old=old[old.in_K562_candidate_family].copy()
    for col in ['knockdown_target_p','knockdown_target_log2fc','q_K562_candidate_pairs']:
        old[col]=pd.to_numeric(old[col],errors='coerce')
    assert not old.duplicated(PAIR).any()
    overlap=pairs.merge(old,on=PAIR,validate='one_to_one',suffixes=('','_old'))
    same=overlap.measured & overlap.gene_pair_measured
    np.testing.assert_allclose(overlap.loc[same,'p'],overlap.loc[same,'knockdown_target_p'],rtol=1e-10,atol=1e-14)
    np.testing.assert_allclose(overlap.loc[same,'knockdown_log2FC'],overlap.loc[same,'knockdown_target_log2fc'],rtol=1e-10,atol=1e-14)
    union=pd.concat([pairs[PAIR+['p']],old[PAIR+['knockdown_target_p']].rename(columns={'knockdown_target_p':'p'})]).drop_duplicates(PAIR)
    union['q_expanded_K562_family']=helper.bh(union.p)
    measured_union=union.p.notna()
    np.testing.assert_allclose(union.loc[measured_union,'q_expanded_K562_family'],false_discovery_control(union.loc[measured_union,'p']),rtol=1e-10,atol=1e-14)
    pairs=pairs.merge(union[PAIR+['q_expanded_K562_family']],on=PAIR,validate='one_to_one').merge(
        old[PAIR+['q_K562_candidate_pairs']],on=PAIR,how='left',validate='one_to_one')
    pairs['perturbation_supported']=pairs.measured & ~pairs.self_knockdown & pairs.q_expanded_K562_family.le(.05)
    write(root/'evidence/all210_unique_pairs.tsv.gz',pairs);write(root/'evidence/expanded_BH_family.tsv.gz',union)
    comp=comp.merge(pairs,on=PAIR+['tf_matrix_symbol','target_matrix_symbol'],validate='many_to_one')
    # ChIP must support this exact component, not another TF at the same SNP.
    peaks=read(P/'evidence/chip_hits.tsv.gz')
    hitkeys=set(zip(peaks.variant_key,peaks.TF))
    comp['component_chip_peak']=[(k,t) in hitkeys for k,t in zip(comp.variant_key,comp.tf_component)]
    comp=comp.merge(universe[['variant_key','previously_audited','ai_status','robust_gain','robust_loss','UTR_overlap','noncoding_exon_overlap']],on='variant_key',validate='many_to_one')
    airows=[]
    for key,g in primary.groupby('match_key'):
        stable=g[g.all_context_sign_stable]
        signs=set(stable.direction)
        families=stable.model.nunique()
        both=set(stable.endpoint)=={'accessibility','reporter'}
        airows.append(dict(variant_key=key,AI_all_context_families=families,AI_both_endpoints=both and families>=2 and len(signs)==1,
            AI_robust_readouts=len(stable),AI_direction=next(iter(signs)) if len(signs)==1 else 'mixed_or_none'))
    comp=comp.merge(pd.DataFrame(airows),on='variant_key',how='left',validate='many_to_one')
    comp['TF_FP_gene_scope_pass']=comp.scope_state.eq('in_scope') & comp.expressed_both & comp.target_expressed_both & comp.complete_in_fp
    comp['AI_legacy_pass']=comp.ai_status.eq('multifamily_direction_concordant')
    comp['joint_support']=comp.TF_FP_gene_scope_pass & comp.AI_legacy_pass & comp.perturbation_supported
    comp['joint_strict_endpoints']=comp.joint_support & comp.AI_both_endpoints.fillna(False)
    comp['perturbation_interpretation']='Total TF knockdown effect; directness, CRE mediation and variant mediation unproven'
    comp['AI_gene_direction_comparable']=False
    # Audit all available traits, including singleton or flagged regions, before
    # choosing a display trait. Regional flags are never erased.
    genetics=read(source_paths[3]);loc=read(source_paths[6])
    assert not loc.duplicated(['trait','locus_id']).any()
    g=genetics.merge(loc[['trait','locus_id','finemap_artifact_complete','kmax10_saturation_screen','scientific_qc']],
        on=['trait','locus_id'],validate='many_to_one',suffixes=('','_region'))
    pip=pd.to_numeric(g.finemap_pip,errors='coerce')
    region=g.finemap_artifact_complete.eq(True)&g.kmax10_saturation_screen.eq(False)
    variant=g.reference_status.eq('reference_validated_normalized') & g.normalized_duplicate_key.eq(False) & g.low_ld_mac_lt20.eq(False) & g.finemap_duplicate_key.eq(False) & pip.between(0,1)
    g['frozen_genetic_screen_pass']=region & variant
    assert set(g.loc[g.frozen_genetic_screen_pass,'variant_key'])==set(universe.variant_key)
    g['eligible_FINEMAP_PIP']=pip.where(g.frozen_genetic_screen_pass)
    g['genetic_evidence_basis']=np.where(g.frozen_genetic_screen_pass,'frozen_unsaturated_region_and_variant_screen','original_flagged_not_eligible')
    g['independent_search_stability']='not_verified_here'
    # Apply documented completed variant-specific recovery only as a new overlay.
    mac= B/'rs144204502_mac_sensitivity_20261103/collection/summary.json'
    if not mac.exists():
        mac=B/'rs144204502_mac_sensitivity_20261103/comparison/final_collection_summary.json'
    if mac.exists():
        m=json.loads(mac.read_text());assert m['completed']==m['expected']==12
        assert all(b['target_pip_min']==b['target_pip_max']==1 and b['max_posterior_at_cap']==0 for b in m['branches'])
        use=g.rsid.eq('rs144204502')&g.trait.eq('MCV')
        g.loc[use,'eligible_FINEMAP_PIP']=1.;g.loc[use,'genetic_evidence_basis']='completed_MAC20_MAC50_12_search_variant_overlay'
        g.loc[use,'independent_search_stability']='passed_completed_MAC_pilot'
        hashes[str(mac)]=helper.sha(mac)
    stab=B/'manuscript_evidence_audit_20261102/tables/genetic_stability_summary.tsv'
    if not stab.exists():stab=B/'manuscript_evidence_audit_20261102/genetic_stability_summary.tsv'
    if stab.exists():
        st=read(stab)
        for row in st.itertuples():
            if row.rsid!='rs144204502' and row.all_scheduled_searches_complete and row.max_new_P_k10<.05:
                use=g.rsid.eq(row.rsid)&g.trait.eq(row.trait)
                g.loc[use,'independent_search_stability']='completed_repeated_searches_see_prior_report'
        hashes[str(stab)]=helper.sha(stab)
    g['genetic_screen_pass']=g.eligible_FINEMAP_PIP.notna()
    g['PIP_ge05']=g.eligible_FINEMAP_PIP.ge(.5);g['PIP_ge09']=g.eligible_FINEMAP_PIP.ge(.9)
    write(root/'evidence/all14_genetic_screen_overlay.tsv.gz',g)
    selected=g.sort_values(['genetic_screen_pass','eligible_FINEMAP_PIP'],ascending=[False,False]).drop_duplicates('variant_key')
    cols=['variant_key','trait','locus_id','eligible_FINEMAP_PIP','genetic_screen_pass','genetic_evidence_basis','independent_search_stability',
          'PIP_ge05','PIP_ge09','gctb_PIP','gctb_GelmanRubin_R','gctb_match_status','gctb_rhat_flag','gctb_skeptical','scientific_qc','cross_reference_af_difference_gt01']
    selected=selected[cols].rename(columns={'trait':'display_trait','locus_id':'display_locus'})
    comp=comp.merge(selected,on='variant_key',how='left',validate='many_to_one')
    comp['joint_support'] &= comp.genetic_screen_pass.fillna(False)
    comp['joint_strict_endpoints'] &= comp.genetic_screen_pass.fillna(False)
    comp['review_tier']=np.select([comp.joint_strict_endpoints & comp.PIP_ge09,comp.joint_strict_endpoints & comp.PIP_ge05,
        comp.joint_strict_endpoints,comp.joint_support],['A_PIP_ge09','B_PIP_ge05','C_lower_PIP','D_AI_endpoint_gap'],default='not_joint_supported')
    write(root/'evidence/all_component_chain_overlay.tsv.gz',comp)
    focus=comp[comp.joint_support].sort_values(['eligible_FINEMAP_PIP','q_expanded_K562_family'],ascending=[False,True])
    display=['rsid','variant_key','display_trait','eligible_FINEMAP_PIP','tf_component','TF','motif_id','footprint_ids','element','gene','score','modulation',
        'knockdown_log2FC','p','q_K562_candidate_pairs','q_all210_pairs','q_expanded_K562_family','component_chip_peak','all_component_peaks',
        'ai_status','AI_direction','AI_robust_readouts','AI_both_endpoints','review_tier','UTR_overlap','noncoding_exon_overlap','previously_audited',
        'gctb_PIP','gctb_GelmanRubin_R','gctb_match_status','genetic_evidence_basis','independent_search_stability','scientific_qc']
    write(root/'small/joint_supported_chains.tsv',focus[display].drop_duplicates())
    significant=comp[comp.perturbation_supported]
    write(root/'small/all_significant_pair_chain_review.tsv',significant[display+['scope_state','target_expressed_both','joint_support']].drop_duplicates())
    vstats=comp.groupby('variant_key').agg(TF_gene_pairs=('chain_row','size'),measured_component_rows=('measured','sum'),
        significant_perturbation=('perturbation_supported','any'),joint_support=('joint_support','any'),strict_endpoint_support=('joint_strict_endpoints','any'))
    vr=universe.merge(vstats,on='variant_key',how='left',validate='one_to_one').merge(selected,on='variant_key',validate='one_to_one')
    vr['pair_audit_status']=np.where(vr.TF_gene_pairs.isna(),'no_scannable_TF_FP_gene_chain','audited')
    write(root/'small/all210_review.tsv',vr)
    sanity=comp[comp.rsid.eq('rs529511141')&comp.tf_component.eq('GMEB1')&comp.gene.eq('CCND3')]
    assert len(sanity)>0 and sanity.measured.all() and not sanity.perturbation_supported.any()
    assert np.allclose(sanity.knockdown_log2FC,-.0076703873172831)
    assert not comp.loc[comp.self_knockdown,'joint_support'].any()
    # Exact component matching protects against attributing MAFK effects to JUN.
    for row in focus.itertuples():
        assert (row.tf_gene_id,row.target_gene_id) in set(map(tuple,pairs[pairs.perturbation_supported][PAIR].to_numpy()))
    assert all(helper.sha(Path(path))==h for path,h in hashes.items())
    summary=dict(status='complete_validated',variants=210,component_rows=len(comp),current_unique_pairs=len(pairs),
        measured_current_pairs=int(pairs.measured.sum()),current_unique_nonself_significant=int(pairs.perturbation_supported.sum()),
        old_K562_family_pairs=len(old),expanded_family_pairs=len(union),expanded_family_measured=int(measured_union.sum()),
        previous_measured_pairs_regression_checked=int(same.sum()),
        joint_support_variants=int(focus.variant_key.nunique()),joint_support_TF_gene_pairs=int(len(focus[PAIR].drop_duplicates())),
        strict_endpoint_variants=int(focus.loc[focus.joint_strict_endpoints,'variant_key'].nunique()),
        joint_PIP_ge05_variants=int(focus.loc[focus.PIP_ge05,'variant_key'].nunique()),
        joint_PIP_ge09_variants=int(focus.loc[focus.PIP_ge09,'variant_key'].nunique()),
        joint_with_exact_TF_chip_variants=int(focus.loc[focus.component_chip_peak,'variant_key'].nunique()),
        newly_audited_joint_variants=int(focus.loc[~focus.previously_audited,'variant_key'].nunique()),
        tier_variant_counts={k:int(x.variant_key.nunique()) for k,x in focus.groupby('review_tier')},
        primary_FDR='BH across union of original K562 candidate TF-gene family and all new 210-candidate pairs, before AI/PIP selection; q<=0.05; self knockdown excluded from support',
        genetic_QC_scope='Frozen artifact+non-saturation+variant screen, not a claim all regions have repeated-search and full LD validation; original flags retained',
        GCTB_scope='Separate PIP and flags; does not substitute FINEMAP or supply independent replication; MRV global convergence warning remains',
        AI_scope='Original multifamily direction rule preserved; stricter tier additionally requires both accessibility and reporter all-context stable, no gene-specific effect claim',
        perturbation_scope='Gene-knockdown total effect; not proof of direct TF binding, CRE-mediated or allelic regulation',source_sha256=hashes)
    save(root/'small/COMPLETE.json',summary)
    print(json.dumps({k:v for k,v in summary.items() if k!='source_sha256'},indent=2),flush=True)
    print(focus[display].drop_duplicates().to_string(index=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True)
    main(p.parse_args().root)
