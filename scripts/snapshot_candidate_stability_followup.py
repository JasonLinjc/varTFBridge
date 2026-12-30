#!/usr/bin/env python3
"""Append a timestamped stability overlay; never modify frozen candidate evidence."""
import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd


BASE = Path('/__vartfbridge__/work/varTFBridge')


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(root):
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    out = root / 'snapshots' / stamp
    out.mkdir(parents=True, exist_ok=False)
    source = BASE / 'cs210_perturbseq_joint_20261105'
    review_path = source / 'reports/all210_review.tsv'
    if not review_path.exists():
        review_path = source / 'small/all210_review.tsv'
    review = pd.read_csv(review_path, sep='\t')
    assert len(review) == 210 and review.rsid.is_unique
    rows = []
    for variant in ['rs529511141', 'rs187500777']:
        runroot = BASE / f'{variant}_finemap_20261105'
        for path in sorted(runroot.glob('*/runs/*/COMPLETE.json')):
            data = json.loads(path.read_text())
            rows.append(dict(rsid=variant, trait=path.parts[-4], run=path.parent.name,
                             receipt=str(path), receipt_sha256=sha256(path),
                             **{k: v for k, v in data.items() if k != 'posterior_k'}))
    runs = pd.DataFrame(rows)
    runs.to_csv(out / 'completed_searches.tsv', sep='\t', index=False)
    summaries = []
    if len(runs):
        for (rsid, trait), group in runs.groupby(['rsid', 'trait']):
            large = group[group.cap > 10]
            summaries.append(dict(
                rsid=rsid, trait=trait, completed=len(group), expected=9,
                larger_cap_completed=len(large),
                large_PIP_min=float(large.target_pip.min()) if len(large) else None,
                large_PIP_max=float(large.target_pip.max()) if len(large) else None,
                observed_PIP_instability=bool(len(large) > 1 and large.target_pip.max()-large.target_pip.min() > .05),
                observed_cap_saturation=bool(len(large) and (large.posterior_at_cap >= .05).any()),
                numerical_warning=bool(len(large) and (large[['negative_h2_count', 'missing_sd_config_count', 'nonfinite_log10bf_count']] > 0).any().any()),
                status='complete_needs_final_collection' if len(group) == 9 else 'partial_no_clearance'))
    pd.DataFrame(summaries).to_csv(out / 'trait_search_snapshot.tsv', sep='\t', index=False)
    collected = []
    for variant in ['rs529511141', 'rs187500777']:
        for path in (BASE/f'{variant}_finemap_20261105').glob('*/comparison/summary.json'):
            data = json.loads(path.read_text())
            collected.append(dict(rsid=variant, trait=path.parts[-3], path=str(path),
                                  sha256=sha256(path), summary=data))
    (out/'collected_trait_summaries.json').write_text(json.dumps(collected, indent=2)+'\n')
    # Separate dimensions: a significant TF perturbation cannot compensate for
    # weak or unstable variant-level genetic evidence.
    review['followup_genetic_status'] = review.independent_search_stability.fillna('not_verified_here')
    review['followup_action'] = 'retain_original_evidence_no_new_search'
    for rsid in ['rs529511141', 'rs187500777']:
        matching = [r for r in summaries if r['rsid'] == rsid]
        unstable = any(r['observed_PIP_instability'] or r['observed_cap_saturation'] for r in matching)
        finished = matching and all(r['completed'] == 9 for r in matching) and len(matching) == (2 if rsid == 'rs529511141' else 3)
        status = ('observed_search_instability_complete' if finished else 'observed_search_instability_partial') if unstable else ('completed_review_needed_trait_specific' if finished else 'audit_or_search_pending_no_clearance')
        review.loc[review.rsid.eq(rsid), 'followup_genetic_status'] = status
        review.loc[review.rsid.eq(rsid), 'followup_action'] = 'complete_preserved_input_cap_sensitivity_and_review_LD'
    review['followup_evidence_tier'] = 'scope_or_AI_or_genetic_support_incomplete'
    basic = (review.genetic_screen_pass.eq(True) & review.supported_chain.eq(True)
             & review.ai_status.eq('multifamily_direction_concordant')
             & review.scope_state.eq('in_scope'))
    review.loc[basic, 'followup_evidence_tier'] = 'FOODIE_AI_genetic_screen_support_stability_separate'
    review.loc[basic & review.eligible_FINEMAP_PIP.ge(.5), 'followup_evidence_tier'] = 'higher_PIP_FOODIE_AI_stability_separate'
    review.loc[review.joint_support.eq(True), 'followup_evidence_tier'] = 'joint_perturbation_support_lower_PIP'
    review.loc[review.followup_genetic_status.str.startswith('observed_search_instability'), 'followup_evidence_tier'] = 'genetic_instability_hold'
    review['literature_role'] = 'not_reaudited_in_this_followup'
    review.loc[review.rsid.eq('rs187500777'), 'literature_role'] = 'AP1_JUN_HK1_functional_reference_separate_from_MAFK_hypothesis'
    review['followup_TF_binding_caveat'] = ''
    review.loc[review.rsid.eq('rs187500777'), 'followup_TF_binding_caveat'] = 'Published NF-E2_p18_MAFK antibody supershift not observed; JUN supershift positive. MAFK perturbation remains significant but direct occupancy unresolved.'
    review.to_csv(out / 'all210_stratified_overlay.tsv', sep='\t', index=False)
    chains = pd.read_csv(source/'evidence/all_component_chain_overlay.tsv.gz', sep='\t')
    chosen = chains[chains.rsid.eq('rs187500777') & chains.gene.eq('HK1')].copy()
    chosen['literature_allelic_binding_support'] = chosen.tf_component.eq('JUN')
    chosen['literature_source'] = ''
    chosen.loc[chosen.tf_component.eq('JUN'), 'literature_source'] = 'https://haematologica.org/article/view/5341'
    chosen['literature_interpretation'] = 'JUN component tested; does not identify its dimer partner or validate MAFK'
    chosen['published_supershift_result'] = 'not_assigned'
    chosen.loc[chosen.tf_component.eq('JUN'), 'published_supershift_result'] = 'positive'
    chosen.loc[chosen.tf_component.isin(['MAFK', 'FOS']), 'published_supershift_result'] = 'not_observed_under_tested_conditions'
    chosen['antibody_identity_source'] = ''
    chosen.loc[chosen.tf_component.eq('MAFK'), 'antibody_identity_source'] = 'https://datasheets.scbt.com/sc-16276.pdf'
    chosen.loc[chosen.tf_component.isin(['MAFK', 'FOS']), 'literature_source'] = 'https://haematologica.org/article/view/5341'
    chosen.loc[chosen.tf_component.eq('MAFK'), 'literature_interpretation'] = 'NF-E2 p18 sc-16276X identifies MafK; supershift was not observed. Does not prove no binding, but prevents claiming published direct MAFK binding support.'
    chosen.to_csv(out / 'rs187500777_HK1_TF_branches.tsv', sep='\t', index=False)
    metadata = dict(timestamp_UTC=stamp, variants=len(review), original_sha256=sha256(review_path),
                    original_review=str(review_path), search_summaries=summaries,
                    tiers=review.followup_evidence_tier.value_counts().to_dict(),
                    original_results_preserved=True,
                    interpretation='Snapshot only; original columns retained. No PIP imputation, no pending-task clearance. Literature role and exact-TF perturbation are separate dimensions.')
    (out/'snapshot.json').write_text(json.dumps(metadata, indent=2, allow_nan=False)+'\n')
    print(out)
    print(json.dumps(metadata, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True, type=Path)
    main(parser.parse_args().root)
