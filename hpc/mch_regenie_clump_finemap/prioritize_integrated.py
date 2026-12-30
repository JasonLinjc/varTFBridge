#!/usr/bin/env python3
"""Deduplicate FOODIE candidates without pooling traits or model predictions."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path('/__vartfbridge__/work')
PANEL = BASE / 'finemap_gctb_foodie_ai_20261010/panel'
AI = BASE / 'varTFBridge/foodie702_four_models_20260924'
LINKS = BASE / 'varTFBridge/latest_hg38_gwfm_foodie_tf_gene_20260920/output/latest_gwfm_pip01_foodie_tf_gene_links.tsv.gz'
TRAITS = 'HC HLDRC HLSRP HP IRF MCH MCHC MCV MRV MSCV RBC RBCDW RC RP'.split()
# Existing audited global parameter Rhat flags (report 2026-09-19); not a claim
# that the other traits passed every convergence diagnostic.
GLOBAL_RHAT_FLAGS = {'HP','MCH','MCHC','MSCV','MRV','IRF','RC','RP'}
PRIOR = 'rs79548834 rs144204502 rs140674337 rs4332427 rs187500777 rs10133795 rs34819705 rs146365324 rs1123339 rs191936807 rs3213141 rs2720659 rs118072619'.split()


def read(path):
    with (gzip.open(path, 'rt') if str(path).endswith('.gz') else path.open()) as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write(path, rows, fields=None):
    if fields is None:
        fields = list(rows[0]) if rows else ['variant_key']
    with (gzip.open(path, 'wt') if str(path).endswith('.gz') else path.open('w')) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return float('nan')


def yes(value):
    return str(value).lower() == 'true'


def qc_flags(row):
    flags = []
    if row['reference_status'] != 'reference_validated_normalized':
        flags.append('reference_unresolved')
    if row['gctb_match_status'] != 'exact_hg38_allele_pair':
        flags.append('gctb_not_uniquely_matched')
    for key in ['finemap_duplicate_key','normalized_duplicate_key','gctb_rhat_flag',
                'gctb_rhat_missing_or_nonfinite','gctb_pip_invalid','gctb_skeptical',
                'low_ld_mac_lt20','cross_reference_af_difference_gt01','oversized',
                'kmax10_saturation_screen']:
        if yes(row.get(key)):
            flags.append(key)
    if row['trait'] in GLOBAL_RHAT_FLAGS:
        flags.append('trait_global_parameter_rhat_flag')
    if not math.isfinite(number(row['finemap_pip'])):
        flags.append('finemap_pip_invalid')
    return flags


def tier_for(rows):
    dual = [r for r in rows if number(r['finemap_pip']) >= .9 and number(r['gctb_PIP']) >= .9]
    clean = [r for r in dual if not r['selection_qc_flags']]
    if clean:
        return 'A_dual_high_screen_pass', clean
    if dual:
        return 'B_dual_high_review_required', dual
    corroborated = [r for r in rows if not r['selection_qc_flags']
                    and max(number(r['finemap_pip']), number(r['gctb_PIP'])) >= .9
                    and min(number(r['finemap_pip']), number(r['gctb_PIP'])) >= .1]
    if corroborated:
        return 'C_one_high_other_moderate', corroborated
    high = [r for r in rows if number(r['finemap_pip']) >= .9 or number(r['gctb_PIP']) >= .9]
    if high:
        return 'D_single_high_or_discordant_review', high
    return 'E_moderate_only', rows


def row_rank(row):
    f, g = number(row['finemap_pip']), number(row['gctb_PIP'])
    g = g if math.isfinite(g) else -1
    return (-len(row['selection_qc_flags'].split(';')) if row['selection_qc_flags'] else 0,
            min(f, g), f, g, row['trait'])


def main(out):
    out.mkdir(parents=True, exist_ok=False)
    inputs = []
    selection, all_foodie = [], []
    for trait in TRAITS:
        root = PANEL / 'traits' / trait
        qpath = root / 'locus_qc.tsv'
        q = {r['locus_id']:r for r in read(qpath)}
        inputs += [qpath, root/'foodie_intersection_pip01.tsv.gz', root/'foodie_intersection_all.tsv.gz']
        for name, target in [('foodie_intersection_pip01.tsv.gz', selection),
                             ('foodie_intersection_all.tsv.gz', all_foodie)]:
            for row in read(root / name):
                row['kmax10_saturation_screen'] = q[row['locus_id']]['kmax10_saturation_screen']
                row['finemap_pip_sum'] = q[row['locus_id']]['finemap_pip_sum']
                row['selection_qc_flags'] = ';'.join(qc_flags(row))
                target.append(row)
    assert len(selection) == 1463
    grouped = defaultdict(list)
    for row in selection:
        grouped[row['variant_key']].append(row)
    assert len(grouped) == 481
    # Preserve lower-PIP trait evidence as well, instead of showing only successes.
    all_selected = [r for r in all_foodie if r['variant_key'] in grouped]
    assert len({(r['variant_key'],r['trait']) for r in all_selected}) == len(all_selected)
    evidence = defaultdict(list)
    for row in all_selected:
        evidence[row['variant_key']].append(row)
    model_path = AI / 'outputs/primary_edit_scores.tsv.gz'
    candidates_path = AI / 'inputs/candidates.tsv'
    models = defaultdict(list)
    for row in read(model_path):
        if row['interpretation'] == 'resolved' and row['status'] == 'ok':
            models[row['match_key']].append(row)
    mapping = {r['variant_key']:r['match_key'] for r in read(candidates_path) if r['match_key']}
    links = defaultdict(list)
    for row in read(LINKS):
        key = mapping.get(row['variant_key'])
        if key in grouped:
            row['normalized_variant_key'] = key
            links[key].append(row)
    inputs += [model_path, candidates_path, LINKS]
    result = []
    for key, rows in grouped.items():
        tier, supports = tier_for(rows)
        best = max(supports, key=row_rank)
        ai = models.get(key, [])
        strong = [r for r in ai if number(r['absolute_effect_rank_within_candidate_set']) >= .9
                  and yes(r['orientation_sign_agrees'])
                  and (number(r['position_contexts']) <= 1 or yes(r['position_sign_stable']))]
        target = sorted(links.get(key, []), key=lambda r: number(r['re2g_score']), reverse=True)
        genes = list(dict.fromkeys(r['target_gene'] for r in target if r['target_gene']))
        tf = sorted({r['primary_tf'] for r in target if r['primary_tf']})
        changes = sorted({r['exact_allele_specific_tf_changes'] for r in target if r['exact_allele_specific_tf_changes']})
        row = dict(variant_key=key, rsids=';'.join(sorted({r['rsid'] for r in rows})),
            tier=tier, representative_trait=best['trait'], finemap_pip=best['finemap_pip'],
            gctb_pip=best['gctb_PIP'], gctb_rhat=best['gctb_GelmanRubin_R'],
            effect_allele=best['alt'], gwas_beta_alt=best['gwas_beta_alt'],
            supporting_traits=';'.join(sorted(r['trait'] for r in supports)),
            n_supporting_traits=len(supports), n_traits_with_foodie_regional_results=len(evidence[key]),
            representative_qc_flags=best['selection_qc_flags'],
            other_trait_warnings=';'.join(r['trait']+':'+r['selection_qc_flags'] for r in evidence[key] if r['selection_qc_flags']),
            foodie_ids=';'.join(sorted({v for r in rows for v in r['foodie_ids'].split(';') if v})),
            primary_tfs=';'.join(tf), predicted_targets_top3=';'.join(genes[:3]),
            top_re2g_score=target[0]['re2g_score'] if target else '',
            has_existing_allele_specific_motif_prediction=bool(changes),
            mechanism_annotation_status='existing_normalized_key_annotation' if target else 'not_annotated_in_existing_702_set',
            ai_status='scored' if ai else 'unscored',
            ai_model_assays=len(ai), ai_stable_top_decile_model_assays=len(strong),
            ai_strong_contexts=';'.join(r['model']+':'+r['assay']+':'+r['direction'] for r in strong),
            ai_position_robustness='partly_untested' if any(number(r['position_contexts'])<=1 for r in ai) else 'tested_contexts' if ai else 'unscored',
            representative_susie_status=best['susie_status'],
            interpretation='experimental_priority_not_proven_causal; global_SDs_search_LD_and_kmax_review_not_complete')
        result.append(row)
    result.sort(key=lambda r: (r['tier'], -r['n_supporting_traits'],
                              -min(number(r['finemap_pip']), number(r['gctb_pip'])) if math.isfinite(number(r['gctb_pip'])) else 1,
                              r['variant_key']))
    for i, row in enumerate(result, 1):
        row['review_order'] = i
    write(out/'deduplicated_candidates.tsv', result)
    primary = [r for r in result if r['tier'].startswith('A_')]
    write(out/'primary_experimental_shortlist.tsv', primary, list(result[0]))
    write(out/'top30_review.tsv', result[:30])
    write(out/'all_selected_trait_evidence.tsv.gz', all_selected)
    write(out/'candidate_tf_gene_links.tsv.gz', [r for k in grouped for r in links[k]])
    write(out/'candidate_ai_scores.tsv.gz', [r for k in grouped for r in models[k]])
    write(out/'ai_scoring_queue.tsv', [r for r in result if r['ai_status']=='unscored'], list(result[0]))
    prior = []
    for rsid in PRIOR:
        found = [r for r in result if rsid in r['rsids'].split(';')]
        for row in found or [dict(variant_key='',rsids=rsid,tier='not_in_current_FOODIE_PIP01_selection')]:
            prior.append(dict(row, queried_rsid=rsid))
    write(out/'prior13_reassessment.tsv', prior, ['queried_rsid']+list(result[0]))
    summary = dict(input_variant_trait_rows=len(selection), unique_variants=len(result),
        all_trait_evidence_rows=len(all_selected), tiers=dict(Counter(r['tier'] for r in result)),
        primary_variants=[r['rsids'] for r in primary],
        ai_unscored_variants=sum(r['ai_status']=='unscored' for r in result),
        policy='Same-trait support required. No PIP averaging, cross-trait maximum pooling, or model voting. Tier A is provisional experimental priority, not causal certification.',
        qc='Tier A requires no selected variant/locus flags and no previously reported trait-global Rhat>1.2 parameter flag; nonfinite NumSnp1 SD and other global QC remain unresolved.')
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    manifest = {str(p):dict(bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in inputs}
    (out/'input_sha256.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(summary,indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    main(parser.parse_args().out)
