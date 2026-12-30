#!/usr/bin/env python3
"""Join external OT evidence to frozen FOODIE candidates without replacing PIP/QC."""
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re

import pandas as pd

from query_cs210_opentargets import BASE, ROOT, classify_trait


def dump(path, value):
    with path.open('x') as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write('\n')


def finite_number(value):
    return None if pd.isna(value) else float(value)


def main():
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    out = ROOT/'collections'/stamp
    out.mkdir(parents=True, exist_ok=False)
    source = BASE/'cs210_perturbseq_joint_20261105'
    universe_path = source/'reports/all210_review.tsv'
    universe = pd.read_csv(universe_path, sep='\t').fillna('')
    genetics = pd.read_csv(source/'evidence/all14_genetic_screen_overlay.tsv.gz', sep='\t')
    chains = pd.read_csv(source/'evidence/all_component_chain_overlay.tsv.gz', sep='\t').fillna('')
    assert len(universe) == 210 and universe.rsid.is_unique
    variants = {r: json.loads((ROOT/'variants'/f'{r}.json').read_text()) for r in universe.rsid}
    signals = {r['studyLocusId'] for v in variants.values() for r in v['rows'] if classify_trait(r['study']['traitFromSource'])[3]}
    details = {sid: json.loads((ROOT/'signals'/f'{sid}.json').read_text()) for sid in signals}
    genetic_lookup = {(r.rsid, r.trait): r for r in genetics.itertuples()}
    assert len(genetic_lookup) == len(genetics)
    scope_chains = chains[chains.TF_FP_gene_scope_pass.eq(True)]
    candidate_genes = {}
    for rsid, frame in chains.groupby('rsid'):
        candidate_genes[rsid] = {r.target_gene_id: r.gene for r in frame.itertuples() if r.target_gene_id}
    scope_genes = {rsid: set(frame.target_gene_id)-{''} for rsid, frame in scope_chains.groupby('rsid')}
    memberships, l2g_rows, coloc_rows, comparisons, summaries = [], [], [], [], []
    for row in universe.to_dict('records'):
        rsid = row['rsid']
        variant = variants[rsid]
        genes = candidate_genes.get(rsid, {})
        scoped = scope_genes.get(rsid, set())
        vmembers, vl2g, vcoloc = [], [], []
        for record in variant['rows']:
            study = record['study']
            sid = record['studyLocusId']
            matches, provisional, transformed, related = classify_trait(study['traitFromSource'])
            qflags = record['qualityControls']
            sqflags = study['qualityControls']
            cohorts = study['cohorts'] or []
            text = ' '.join(cohorts+[study.get('publicationTitle') or '', study.get('traitFromSource') or '']).lower()
            overlap = 'UKB_overlap_possible' if ('ukb' in text or 'uk biobank' in text) else 'independence_not_established'
            method = record['finemappingMethod'] or ''
            statistical = 'susie' in method.lower() or 'finemap' in method.lower()
            entry = dict(rsid=rsid, variant_id=variant['variant_id'], study_locus_id=sid,
                         study_id=study['id'], OT_trait=study['traitFromSource'],
                         mapped_trait_ids=';'.join(study['traitFromSourceMappedIds']),
                         matched_project_traits=';'.join(matches),
                         provisional_HC_HP_mapping=provisional, transformed_or_stratified=transformed,
                         erythroid_related=related, OT_PIP=record['OT_PIP'],
                         OT_finemapping_method=method, statistical_finemapping_label=statistical,
                         OT_locus_QC=json.dumps(qflags), OT_study_QC=json.dumps(sqflags),
                         OT_QC_flagged=bool(qflags or sqflags), cohorts=';'.join(cohorts),
                         cohort_independence=overlap, author=study['publicationFirstAuthor'],
                         pubmed_id=study['pubmedId'], n_samples=study['nSamples'])
            memberships.append(entry)
            vmembers.append(entry)
            if not related:
                continue
            detail = details[sid]
            lg = sorted(detail['l2g'], key=lambda x: x['score'], reverse=True)
            for rank, pred in enumerate(lg, 1):
                geneid = pred['target']['id']
                rec = dict(rsid=rsid, study_locus_id=sid, study_id=study['id'], OT_trait=study['traitFromSource'],
                           matched_project_traits=';'.join(matches), OT_PIP=record['OT_PIP'],
                           target_id=geneid, OT_gene=pred['target']['approvedSymbol'],
                           L2G_score=pred['score'], L2G_rank=rank,
                           matches_project_rE2G_gene=geneid in genes,
                           matches_scope_TF_FP_gene=geneid in scoped,
                           project_gene=genes.get(geneid, ''),
                           OT_QC_flagged=entry['OT_QC_flagged'], cohort_independence=overlap)
                l2g_rows.append(rec)
                vl2g.append(rec)
            for coloc in detail['coloc']:
                other = coloc['otherStudyLocus']
                target = other['study']['target'] or {}
                geneid = target.get('id') or other.get('qtlGeneId') or ''
                h4, h3 = coloc['h4'], coloc['h3']
                ratio = h4/(h4+h3) if h4 is not None and h3 is not None and h4+h3 > 0 else None
                biosample = (other['study']['biosample'] or {}).get('biosampleName') or ''
                red_context = bool(re.search(r'k562|erythro|reticul|red blood', biosample, re.I))
                blood_context = red_context or bool(re.search(r'blood|hemat|haemat|leuk|lymph|monocyt|neutro|b.cell|t.cell|cd34|cd14|cd4|cd8', biosample, re.I))
                rec = dict(rsid=rsid, study_locus_id=sid, OT_trait=study['traitFromSource'],
                           qtl_locus_id=other['studyLocusId'], qtl_study_id=other['study']['id'],
                           qtl_type=other['study']['studyType'], target_id=geneid,
                           OT_gene=target.get('approvedSymbol', ''),
                           biosample=biosample,
                           explicit_erythroid_or_K562_biosample_label=red_context,
                           blood_or_immune_biosample_label=blood_context,
                           coloc_method=coloc['colocalisationMethod'], h4=h4, h3=h3, clpp=coloc['clpp'],
                           h4_over_h3_plus_h4=ratio,
                           h4_ge08=h4 is not None and h4 >= .8,
                           matches_project_rE2G_gene=geneid in genes,
                           matches_scope_TF_FP_gene=geneid in scoped,
                           project_gene=genes.get(geneid, ''),
                           GWAS_QC_flagged=entry['OT_QC_flagged'],
                           QTL_locus_QC=json.dumps(other['qualityControls']),
                           QTL_study_QC=json.dumps(other['study']['qualityControls']))
                coloc_rows.append(rec)
                vcoloc.append(rec)
            for trait in matches:
                internal = genetic_lookup.get((rsid, trait))
                if internal is None:
                    continue
                own = [x for x in lg if x['target']['id'] in scoped]
                comparisons.append(dict(**entry, project_trait=trait,
                    project_original_FINEMAP_PIP=finite_number(internal.finemap_pip),
                    project_eligible_FINEMAP_PIP=finite_number(internal.eligible_FINEMAP_PIP),
                    project_GCTB_PIP=finite_number(internal.gctb_PIP),
                    project_scientific_QC=internal.scientific_qc,
                    project_independent_search_stability=internal.independent_search_stability,
                    project_genetic_screen_pass=bool(internal.genetic_screen_pass),
                    OT_scope_gene_L2G_max=max((x['score'] for x in own), default=None),
                    OT_scope_genes=';'.join(x['target']['approvedSymbol'] for x in own),
                    comparable_label=not provisional and not transformed,
                    independence='Not an independent replication by default'))
        red = [x for x in vmembers if x['erythroid_related']]
        exact = [x for x in red if x['matched_project_traits'] and not x['provisional_HC_HP_mapping'] and not x['transformed_or_stratified']]
        gene_agree = [x for x in vl2g if x['matches_scope_TF_FP_gene'] and x['L2G_score'] >= .5]
        rE2G_agree = [x for x in vl2g if x['matches_project_rE2G_gene'] and x['L2G_score'] >= .5]
        competitors = [x for x in vl2g if not x['matches_project_rE2G_gene'] and x['L2G_rank'] == 1 and x['L2G_score'] >= .5]
        col_agree = [x for x in vcoloc if x['matches_scope_TF_FP_gene'] and x['h4_ge08']]
        joint_keys = ({(x['study_locus_id'], x['target_id']) for x in gene_agree}
                      & {(x['study_locus_id'], x['target_id']) for x in col_agree})
        joint_genes = sorted({x['OT_gene'] for x in gene_agree
                              if (x['study_locus_id'], x['target_id']) in joint_keys})
        best = max((x for x in exact if x['OT_PIP'] is not None), key=lambda x: x['OT_PIP'], default=None)
        if variant['status'].startswith('not_found'):
            comparison = 'variant_not_found_not_negative'
        elif not red:
            comparison = 'no_erythroid_membership_not_negative'
        elif joint_keys:
            comparison = 'same_signal_scope_gene_L2G_and_coloc_support_review_QC'
        elif gene_agree:
            comparison = 'scope_gene_L2G_support_review_QC'
        elif competitors:
            comparison = 'competing_top_L2G_gene_review'
        else:
            comparison = 'erythroid_membership_gene_support_incomplete'
        summaries.append(dict(**row, OT_lookup_status=variant['status'],
            OT_rsid_confirmed=variant.get('rsid_confirmed'), OT_variant_id=variant['variant_id'],
            OT_GWAS_memberships=len(vmembers), OT_erythroid_memberships=len(red),
            OT_trait_label_matched_memberships=len(exact),
            OT_max_label_matched_PIP=best['OT_PIP'] if best else None,
            OT_max_PIP_trait=best['OT_trait'] if best else None,
            OT_max_PIP_study=best['study_id'] if best else None,
            OT_max_PIP_method=best['OT_finemapping_method'] if best else None,
            OT_max_PIP_QC_flagged=best['OT_QC_flagged'] if best else None,
            OT_rE2G_genes_L2G_ge05=';'.join(sorted({x['OT_gene'] for x in rE2G_agree})),
            OT_scope_genes_L2G_ge05=';'.join(sorted({x['OT_gene'] for x in gene_agree})),
            OT_competing_top_genes=';'.join(sorted({x['OT_gene'] for x in competitors})),
            OT_scope_genes_coloc_h4_ge08=';'.join(sorted({x['OT_gene'] for x in col_agree})),
            OT_same_signal_scope_genes_L2G_coloc=';'.join(joint_genes),
            OT_scope_gene_strong_coloc_biosamples=';'.join(sorted({x['biosample'] for x in col_agree})),
            OT_scope_gene_strong_coloc_explicit_erythroid_or_K562=any(x['explicit_erythroid_or_K562_biosample_label'] for x in col_agree),
            OT_scope_gene_strong_coloc_blood_or_immune=any(x['blood_or_immune_biosample_label'] for x in col_agree),
            OT_comparison_status=comparison,
            OT_interpretation='External locus-gene context; not TF binding validation, independent replication or original QC override'))
    # Keep new search warnings separate, attaching only the latest per-trait review.
    followup = sorted((BASE/'candidate_stability_followup_20261105/status_reviews').glob('*/additional_trait_QC.tsv'))
    new_qc = pd.read_csv(followup[-1], sep='\t') if followup else pd.DataFrame()
    if len(new_qc):
        lookup = {(r.rsid, r.trait): r.new_review_status for r in new_qc.itertuples()}
        for row in comparisons:
            row['latest_followup_trait_QC'] = lookup.get((row['rsid'], row['project_trait']), 'not_reaudited_in_followup')
        for row in summaries:
            row['latest_followup_trait_QC'] = ';'.join(r.trait+':'+r.new_review_status for r in new_qc[new_qc.rsid.eq(row['rsid'])].itertuples())
    tables = {'all210_OT_comparison.tsv': summaries, 'all_GWAS_memberships.tsv.gz': memberships,
              'erythroid_L2G.tsv.gz': l2g_rows, 'erythroid_colocalisations.tsv.gz': coloc_rows,
              'matched_trait_comparison.tsv.gz': comparisons}
    for name, rows in tables.items():
        pd.DataFrame(rows).to_csv(out/name, sep='\t', index=False)
    priority = ['rs4332427', 'rs34651', 'rs10133795', 'rs144204502', 'rs529511141', 'rs187500777', 'rs144758249', 'rs2241701']
    priority_in_scope = [rs for rs in priority if rs in variants]
    pd.DataFrame(summaries).set_index('rsid').loc[priority_in_scope].reset_index().to_csv(out/'priority_variant_comparison.tsv', sep='\t', index=False)
    pd.DataFrame([x for x in comparisons if x['rsid'] in priority]).to_csv(out/'priority_trait_comparison.tsv', sep='\t', index=False)
    pd.DataFrame([x for x in l2g_rows if x['rsid'] in priority and (x['matches_project_rE2G_gene'] or x['L2G_rank']==1)]).to_csv(out/'priority_gene_comparison.tsv', sep='\t', index=False)
    meta = json.loads((ROOT/'raw/metadata_start.attempt0.json').read_text())['data']['meta']
    result = dict(variants=210, metadata=meta, variant_status_counts=dict(Counter(v['status'] for v in variants.values())),
                  comparison_status_counts=dict(Counter(x['OT_comparison_status'] for x in summaries)),
                  GWAS_memberships=len(memberships), erythroid_unique_signals=len(signals),
                  L2G_rows=len(l2g_rows), colocalisation_rows=len(coloc_rows), trait_comparisons=len(comparisons),
                  source_sha256=hashlib.sha256(universe_path.read_bytes()).hexdigest(),
                  historical_priority_not_in_210=[rs for rs in priority if rs not in variants],
                  latest_trait_QC_path=str(followup[-1]) if followup else None,
                  all_variants_pagination_complete=True, all_erythroid_signals_pagination_complete=True,
                  caution='Thresholds are descriptive. OT quality flags retained. Cohort independence not assumed. Missing is not PIP=0. No change to internal PIP, priorities or QC.')
    dump(out/'COMPLETE.json', result)
    print(out)
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
