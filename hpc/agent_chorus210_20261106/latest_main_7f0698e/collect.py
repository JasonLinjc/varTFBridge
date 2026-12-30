"""Validate new Chorus outputs and add separate evidence gates to frozen rows."""
import gzip
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

B = Path('/__vartfbridge__/work/varTFBridge')
R = B/'agent_chorus210_20261106/latest_main_7f0698e'
OLD = B/'cs_210_uniform_scope_20261105'
JOINT = B/'cs210_perturbseq_joint_20261105'


def read(p):
    return pd.read_csv(p, sep='\t', keep_default_na=False, dtype=str)


def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda: f.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def save(p, value):
    p.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')


def truth(x):
    return str(x).lower() == 'true'


def write(p, table):
    table.to_csv(p, sep='\t', index=False, na_rep='')


def number(x):
    return pd.to_numeric(x, errors='coerce')


def audit_ai():
    frames = []; validation = []; comparison = []
    old_seq = json.loads(gzip.open(OLD/'inputs/sequences.json.gz', 'rt').read())
    old_hashes = {}
    for s in old_seq:
        for mode, branch in [('DNASE', 'long'), ('ATAC', 'long'), ('legnet', 'short')]:
            for shift in ([0] if branch == 'long' else [0, -20, 20]):
                pair = s['long'] if branch == 'long' else s['short'][str(shift)]
                for orientation in ['forward', 'reverse']:
                    hashes = []
                    for label in ['ref', 'alt']:
                        seq = pair[label]
                        if orientation == 'reverse':
                            seq = seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
                        hashes.append(hashlib.sha256(seq.encode()).hexdigest())
                    old_hashes[(s['match_key'], mode, shift, orientation)] = tuple(hashes)
    historic = pd.concat([read(OLD/f'outputs/{m}.tsv.gz') for m in ['chrombpnet', 'legnet']])
    for mode in ['DNASE', 'ATAC', 'legnet']:
        old_meta = json.loads((OLD/f'metadata/{"legnet" if mode == "legnet" else "chrombpnet"}.json').read_text())
        target_meta = next(x for x in old_meta['provenance'] if x['assay'] == ('LentiMPRA' if mode == 'legnet' else mode))
        for shard in range(8):
            p = R/f'predictions/{mode}_{shard}'
            meta = json.loads((p/'receipt.json').read_text())
            assert meta['status'] == 'complete'
            assert meta['weight_sha256'] == target_meta['model_sha256'] == sha(meta['weight_path'])
            for module in meta['modules']:
                assert sha(module['path']) == module['sha256']
            assert meta['output_sha256'] == sha(p/'scores.tsv')
            assert meta['arrays_sha256'] == sha(p/'arrays.npz')
            assert meta['input_sha256'] == sha(R/'inputs/chorus_sequences.json.gz')
            f = read(p/'scores.tsv'); arrays = np.load(p/'arrays.npz')['predictions']
            assert len(f) == len(arrays) == meta['rows'] and np.isfinite(arrays).all()
            for row in f.itertuples():
                values = arrays[int(row.raw_array_row)]
                assert np.allclose(values[0], values[2], atol=1e-6, rtol=1e-5)
                if mode == 'legnet':
                    ref, alt = values[:2, 0]; effect = alt-ref
                    old_shift = -int(row.context_shift)
                else:
                    v = values if row.orientation == 'forward' else values[:, ::-1]
                    a = int(row.score_start0)-int(row.start0); b = int(row.score_end0)-int(row.start0)
                    ref, alt = v[:2, a:b].mean(axis=1); effect = np.log2(alt/ref)
                    old_shift = 0
                np.testing.assert_allclose([ref, alt, effect], [float(row.ref_score), float(row.alt_score), float(row.signed_effect)], atol=1e-10, rtol=1e-10)
                if mode == 'legnet' or int(row.context_shift) == 0:
                    ori = 'forward' if row.orientation == 'forward' else 'reverse'
                    key = (row.variant_key, mode, old_shift, ori)
                    assert (row.sequence_ref_sha256, row.sequence_alt_sha256) == old_hashes[key]
                    prior = historic[(historic.match_key == row.variant_key) & (historic.assay == ('LentiMPRA' if mode == 'legnet' else mode)) & (historic['shift'] == str(old_shift)) & (historic.orientation == ori)]
                    assert len(prior) == 1
                    delta = abs(float(row.legacy_comparable_effect)-float(prior.iloc[0].effect))
                    comparison.append(dict(variant_key=row.variant_key, assay=mode, shift=row.context_shift,
                        orientation=row.orientation, difference=delta, pass_tolerance=delta <= 1e-5))
            frames.append(f); validation.append(dict(assay=mode, shard=shard, rows=len(f), controls_pass=True))
    contexts = pd.concat(frames, ignore_index=True)
    assert len(contexts) == 193*18 and contexts.variant_key.nunique() == 193
    assert not contexts.duplicated(['variant_key', 'assay', 'context_shift', 'orientation']).any()
    write(R/'evidence/chorus_all_contexts.tsv.gz', contexts)
    comp = pd.DataFrame(comparison); assert len(comp) == 193*10
    write(R/'evidence/legacy_AI_comparison.tsv.gz', comp)
    # A tolerance failure is retained as diagnostic; it must block promotion of that variant.
    discrepancy = set(comp.loc[~comp.pass_tolerance, 'variant_key'])
    summaries = []
    for (key, assay), group in contexts.groupby(['variant_key', 'assay'], sort=False):
        assert len(group) == 6
        e = number(group.signed_effect)
        robust = bool((e > 1e-5).all() or (e < -1e-5).all())
        primary = group[(group.context_shift == '0') & (group.orientation == 'forward')].iloc[0]
        summaries.append(dict(variant_key=key, assay=assay, primary_effect=float(primary.signed_effect),
            effect_min=float(e.min()), effect_max=float(e.max()), robust=robust,
            direction='gain' if robust and (e > 0).all() else 'loss' if robust else 'mixed_or_near_zero',
            legacy_tolerance_pass=key not in discrepancy))
    endpoints = pd.DataFrame(summaries); write(R/'small/AI_endpoint_summary.tsv', endpoints)
    records = []
    for key, group in endpoints.groupby('variant_key'):
        d = group.set_index('assay').to_dict('index'); dn, at, le = [d[x] for x in ['DNASE', 'ATAC', 'legnet']]
        both = dn['robust'] and at['robust'] and dn['direction'] == at['direction']
        accessible = dn['robust'] or at['robust']
        conflict = dn['robust'] and at['robust'] and dn['direction'] != at['direction']
        rec = dict(variant_key=key, chorus_completed=True,
            chorus_accessibility_both_concordant=both, chorus_accessibility_conflict=conflict,
            chorus_reporter_robust=le['robust'], chorus_primary_gate=both and le['robust'] and key not in discrepancy,
            chorus_secondary_gate=accessible and not conflict and le['robust'] and key not in discrepancy,
            chorus_cross_endpoint_discordance=le['robust'] and any(x['robust'] and x['direction'] != le['direction'] for x in [dn, at]),
            chorus_legacy_comparison_pass=key not in discrepancy)
        for assay, data in d.items():
            rec.update({f'{assay}_{k}': v for k, v in data.items()})
        records.append(rec)
    save(R/'metadata/AI_VALIDATION.json', dict(contexts=len(contexts), tasks=validation,
         matched_legacy_rows=len(comp), legacy_tolerance_failures=int((~comp.pass_tolerance).sum()),
         max_legacy_effect_difference=float(comp.difference.max()), raw_arrays_independently_recomputed=True))
    return pd.DataFrame(records)


def audit_genetics():
    g = read(JOINT/'evidence/all14_genetic_screen_overlay.tsv.gz')
    original = read(OLD/'evidence/all14_original_genetics.tsv.gz')
    assert g[['variant_key','trait','locus_id']].equals(original[['variant_key','trait','locus_id']])
    formatting = {}
    for col in original:
        differs = g[col] != original[col]
        if differs.any():
            # A previous pandas round-trip shortened scientific notation. Verify
            # numeric identity, then carry the actual source strings unchanged.
            left, right = number(g.loc[differs,col]), number(original.loc[differs,col])
            assert left.notna().all() and right.notna().all()
            np.testing.assert_allclose(left, right, rtol=1e-14, atol=0)
            formatting[col] = int(differs.sum())
    g = pd.concat([original.copy(), g[[c for c in g if c not in original.columns]]], axis=1)
    g['audit_stability'] = 'not_independently_tested'
    g['audit_pip_min'] = number(g.eligible_FINEMAP_PIP)
    g['audit_pip_max'] = number(g.eligible_FINEMAP_PIP)
    g['audit_basis'] = 'frozen_basic_screen_only'
    g['audit_source'] = str(JOINT/'evidence/all14_genetic_screen_overlay.tsv.gz')
    g['audit_representation'] = 'regional_LD_GWAS_review_not_complete'
    g['audit_regional_stability'] = 'not_tested'
    # The previously completed repeat searches do not constitute full LD validation.
    p = B/'manuscript_evidence_audit_20261102/tables/genetic_stability_summary.tsv'
    previous = read(p)
    for row in previous.itertuples():
        if row.rsid == 'rs144204502':
            continue
        use = (g.rsid == row.rsid) & (g.trait == row.trait)
        ok = truth(row.all_scheduled_searches_complete) and float(row.max_new_P_k10) < .05 and float(row.new_pip_max)-float(row.new_pip_min) <= .05
        g.loc[use, 'audit_stability'] = 'repeated_target_stable_LD_pending' if ok else 'unstable'
        g.loc[use, ['audit_pip_min', 'audit_pip_max']] = [float(row.new_pip_min), float(row.new_pip_max)]
        g.loc[use, ['audit_basis', 'audit_source']] = ['completed_target_repeat_searches', str(p)]
    # MAC-specific sensitivity branch; original flags and probabilities stay intact.
    p = B/'rs144204502_mac_sensitivity_20261103/collection/summary.json'
    d = json.loads(p.read_text()); assert d['completed'] == d['expected'] == 12
    valid = all(b['completed'] == 6 and b['max_regional_pip_range'] <= .05 and b['max_posterior_at_cap'] < .05 for b in d['branches'])
    for branch in d['branches']:
        for run in branch['runs']:
            valid &= run['convergence_reported'] and not any(run[k] for k in ['negative_h2_configs', 'missing_sd_configs', 'non_positive_definite_warning', 'nan_likelihood_warning'])
    use = (g.rsid == 'rs144204502') & (g.trait == 'MCV')
    g.loc[use, 'audit_stability'] = 'stable_MAC_sensitivity' if valid else 'unstable'
    g.loc[use, ['audit_pip_min', 'audit_pip_max']] = [min(b['target_pip_min'] for b in d['branches']), max(b['target_pip_max'] for b in d['branches'])]
    g.loc[use, ['audit_basis', 'audit_source', 'audit_regional_stability']] = ['MAC20_MAC50_12_searches', str(p), 'screen_pass' if valid else 'screen_fail']
    g.loc[use, 'audit_representation'] = 'MAC_sensitivity_and_existing_diagnostic_only'
    p = B/'TK1_TNPO1_direction_transcript_20261105/rs34651_sensitivity/comparison/summary.json'
    d = json.loads(p.read_text())
    use = (g.rsid == 'rs34651') & (g.trait == 'RBCDW')
    caps = [c for c in d['cap_summaries'] if c['cap'] >= 20]
    ok = d['stability_screen_pass'] and d['regional_all_variant_pip_stability'] and not d['numerical_warnings_in_larger_cap_runs']
    g.loc[use, 'audit_stability'] = 'stable_target_region_sensitivity' if ok else 'unstable'
    g.loc[use, ['audit_pip_min','audit_pip_max']] = [min(c['target_pip_min'] for c in caps), max(c['target_pip_max'] for c in caps)]
    g.loc[use, ['audit_basis','audit_source','audit_representation','audit_regional_stability']] = ['9_searches_k10_k20_k30',str(p),'existing_input_audit_see_source','screen_pass' if ok else 'screen_fail']
    p = B/'rs2072596_reference_qc_rerun_20261029/attempt2/comparison/summary.json'
    d = json.loads(p.read_text())
    # Retain the two reference branches independently; no cross-reference PIP pooling.
    for branch in d['branches']:
        use = (g.rsid == 'rs2072596') & (g.trait == 'MCH')
        g.loc[use, 'audit_'+branch['branch']+'_summary'] = json.dumps(branch, sort_keys=True)
    g.loc[use, 'audit_basis'] = 'two_reference_branches_differ; coding_scope_exclusion_preserved'
    g.loc[use, 'audit_source'] = str(p)
    for rsid in ['rs187500777', 'rs529511141']:
        p = B/f'{rsid}_finemap_20261105/FINAL_SUMMARY.json'
        d = json.loads(p.read_text())
        for t in d['traits']:
            use = (g.rsid == rsid) & (g.trait == t['trait'])
            caps = [c for c in t['cap_summaries'] if c['cap'] >= 20]
            checks = t['larger_cap_screen']
            required = ['all_runs_complete', 'searches_converged', 'posterior_at_cap_below_005', 'target_pip_range_at_most_005', 'target_in_all_map_model_credible_sets', 'all_map_target_cs_jaccard_at_least_08']
            ok = all(checks[k] for k in required) and not t['numerical_warnings'] and t['audit_representation_pass']
            detail = json.loads((B/f'{rsid}_finemap_20261105'/t['trait']/'comparison/summary.json').read_text())
            regional = detail.get('regional_all_variant_pip_stability', False)
            ok &= regional
            g.loc[use, 'audit_stability'] = 'stable_target_region_sensitivity' if ok else 'unstable_or_cap_saturated'
            g.loc[use, ['audit_pip_min', 'audit_pip_max']] = [min(c['target_pip_min'] for c in caps), max(c['target_pip_max'] for c in caps)]
            g.loc[use, ['audit_basis', 'audit_source', 'audit_representation', 'audit_regional_stability']] = [
                'k20_k30_independent_processes', str(p), 'input_and_sampled_LD_audit_pass' if t['audit_representation_pass'] else 'audit_failed', 'screen_pass' if regional else 'screen_fail']
    g['audit_stable_support'] = g.audit_stability.isin(['stable_MAC_sensitivity', 'stable_target_region_sensitivity', 'repeated_target_stable_LD_pending'])
    g['audit_usable'] = (g.genetic_screen_pass.map(truth) | g.audit_stable_support) & ~g.audit_stability.isin(['unstable', 'unstable_or_cap_saturated'])
    assert g[original.columns].equals(original)
    write(R/'evidence/all14_genetic_overlay.tsv.gz', g)
    # Prefer supported stability rather than cherry-picking another unstable trait's larger PIP.
    selected = g.sort_values(['audit_usable', 'audit_stable_support', 'audit_pip_min'], ascending=False).drop_duplicates('variant_key')
    keep = ['variant_key', 'trait', 'finemap_pip', 'gctb_PIP', 'gctb_rhat_flag', 'gctb_skeptical', 'scientific_qc', 'gwas_beta_alt'] + [c for c in g if c.startswith('audit_')]
    selected = selected[keep].rename(columns={c: 'selected_'+c for c in keep if c != 'variant_key'})
    panel_manifest = B/'foodie_erythroid14_projection_20261022/results/input_manifest.json'
    panel = {Path(p).parent.name for p in json.loads(panel_manifest.read_text()) if p.endswith('/variant_network_projection.tsv.gz')}
    assert len(panel) == 14 and set(g.trait) == panel
    save(R/'metadata/GENETIC_VALIDATION.json', dict(original_rows=len(original), original_columns=len(original.columns),
        all_original_fields_preserved=True, traits=sorted(g.trait.unique()),
        prior_overlay_numeric_formatting_differences=formatting,
        trait_membership_source=str(panel_manifest), trait_membership_verified=True,
        no_new_fits=True, missing_PIP_not_zero=True))
    return selected


def build_chains(ai, genetics):
    chains = read(R/'evidence/TF_FP_gene_chains.tsv.gz')
    for name, keys in [('motif_hits.tsv.gz', ['variant_key','motif_id']), ('re2g_links.tsv.gz', ['variant_key','element','gene_id']), ('TF_FP_gene_chains.tsv.gz', ['variant_key','motif_id','element','gene_id'])]:
        old, new = read(OLD/'evidence'/name), read(R/'evidence'/name)
        assert list(old.columns) == list(new.columns)
        old = old.sort_values(keys).reset_index(drop=True); new = new.sort_values(keys).reset_index(drop=True)
        pd.testing.assert_frame_equal(old, new)
    identity = read(B/'foodie_three_cell_projection_20261021/results_v2/identity/motif_identity.tsv').set_index('motif_id')
    expression = read(B/'foodie_erythroid14_projection_20261022/results/scaffold/K562.gene_expression.tsv.gz').set_index('gene_id')
    fp = read(B/'foodie_three_cell_20261020/input/K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz').set_index('footprint_id')
    peaks = read(R/'evidence/chip_hits.tsv.gz'); peak_keys = set(zip(peaks.variant_key, peaks.TF))
    parts = []
    for row in chains.to_dict('records'):
        ident = identity.loc[row['motif_id']]
        symbols, gids = ident.human_tf_symbols.split('::'), ident.human_ensembl_ids.split(';')
        assert len(symbols) == len(gids)
        chrom, pos, _ = row['variant_key'].split(':'); p0 = int(pos)-1
        for fpid in row['footprint_ids'].split(';'):
            f = fp.loc[fpid]; fs, fe = int(f.Start), int(f.End)
            cs, ce = int(row['CRE_start0']), int(row['CRE_end0'])
            assert fs <= p0 < fe and cs <= p0 < ce and f.Chrom == 'chr'+chrom
            for sym, gid in zip(symbols, gids):
                gid = gid.split('.')[0]; target = row['gene_id'].split('.')[0]
                item = dict(row, footprint_id=fpid, footprint_chrom=f.Chrom, footprint_start0=fs, footprint_end0=fe,
                    tf_component=sym, tf_gene_id=gid, target_gene_id=target,
                    original_FP_motif_assignment=f.motif_assignment_status, original_FP_primary_TF=f.primary_TF,
                    original_FP_motif_id=f.primary_motif_id, original_FP_candidate_TFs=f.candidate_TFs,
                    motif_identity_basis=ident.identity_basis, direct_variant_CRE_overlap=True,
                    footprint_CRE_overlap='full' if cs <= fs and fe <= ce else 'partial',
                    component_chip_peak=(row['variant_key'], sym) in peak_keys,
                    re2g_accession='ENCFF976OKL', re2g_type='DNase-only',
                    re2g_interpretation='released predicted link; not causal probability',
                    allele_specific_binding='not_established_by_this_audit',
                    CAGE_status='not_uniformly_recounted_by_strand; no quantitative CAGE gate')
                for label, gene in [('TF', gid), ('target', target)]:
                    for rep in ['rep1', 'rep2']:
                        item[label+'_'+rep+'_TPM'] = expression.at[gene, rep] if gene in expression.index else ''
                parts.append(item)
    out = pd.DataFrame(parts)
    pair = read(JOINT/'evidence/all210_unique_pairs.tsv.gz')
    pair_cols = ['tf_gene_id', 'target_gene_id', 'measured', 'measurement_status', 'p', 'knockdown_log2FC', 'self_knockdown', 'q_all210_pairs', 'q_expanded_K562_family', 'q_K562_candidate_pairs', 'perturbation_supported']
    out = out.merge(pair[pair_cols], on=['tf_gene_id','target_gene_id'], how='left', validate='many_to_one')
    assert out.measurement_status.notna().all()
    out = out.merge(ai, on='variant_key', how='left', validate='many_to_one').merge(genetics, on='variant_key', how='left', validate='many_to_one')
    scope = read(R/'evidence/uniform_scope.tsv')
    out = out.merge(scope[['variant_key','UTR_overlap','splice_flags','noncoding_exon_overlap']], on='variant_key', validate='many_to_one')
    out['TF_FP_CRE_gene_gate'] = out.scope_state.eq('in_scope') & out.expressed_both.map(truth) & out.target_expressed_both.map(truth) & out.complete_in_fp.map(truth)
    out['hypothesis_class'] = 'sequence_motif_hypothesis'
    out.loc[out.component_chip_peak, 'hypothesis_class'] = 'motif_plus_selected_regional_ChIP'
    out['gene_identity_resolution'] = 'predicted_link_competitors_retained'
    out['literature_role'] = 'not_newly_systematically_reviewed'
    out.loc[out.rsid.eq('rs187500777') & out.tf_component.eq('JUN'), 'literature_role'] = 'published_cJun_binding_reporter_case; not inferred from MAFK_perturbation'
    out.loc[out.rsid.eq('rs187500777') & out.tf_component.eq('MAFK'), 'literature_role'] = 'published_MafK_supershift_not_observed; TF_knockdown_may_be_indirect'
    out['tier'] = 'not_jointly_supported'
    gate = out.TF_FP_CRE_gene_gate & out.chorus_secondary_gate.fillna(False) & out.selected_audit_usable.fillna(False)
    pip = number(out.selected_audit_pip_min)
    out.loc[gate, 'tier'] = 'functional_exploration_low_PIP'
    out.loc[gate & pip.ge(.1), 'tier'] = 'moderate_genetics_followup'
    out.loc[gate & pip.ge(.5), 'tier'] = 'high_PIP_stability_or_AI_context_pending'
    out.loc[gate & pip.ge(.5) & out.selected_audit_stable_support & out.chorus_primary_gate, 'tier'] = 'priority_supported_sensitivity'
    out['remaining_limits'] = 'TF identity/allelic binding and causal target remain hypotheses; AI endpoints do not give gene-specific expression direction'
    out['all_competing_rE2G_targets'] = out.variant_key.map(out.groupby('variant_key').gene.agg(lambda s: ';'.join(sorted(set(s)))))
    out['all_competing_motif_TFs'] = out.variant_key.map(out.groupby('variant_key').tf_component.agg(lambda s: ';'.join(sorted(set(s)))))
    write(R/'evidence/all_component_chain_overlay.tsv.gz', out)
    cols = ['rsid','variant_key','tf_component','footprint_id','gene','score','TF_rep1_TPM','target_rep1_TPM','component_chip_peak','original_FP_motif_assignment','selected_trait','selected_finemap_pip','selected_audit_pip_min','selected_audit_pip_max','selected_audit_stability','selected_gctb_PIP','selected_gctb_rhat_flag','DNASE_primary_effect','ATAC_primary_effect','legnet_primary_effect','chorus_primary_gate','chorus_secondary_gate','chorus_cross_endpoint_discordance','q_expanded_K562_family','literature_role','UTR_overlap','all_competing_rE2G_targets','tier']
    selected = out[out.tier.isin(['priority_supported_sensitivity', 'high_PIP_stability_or_AI_context_pending', 'moderate_genetics_followup'])]
    write(R/'small/prioritized_chains.tsv', selected[cols].sort_values(['tier','rsid','gene','tf_component']))
    return out


def transcript_context(chains):
    """Retain all linked-gene transcripts and version mismatches, without CAGE claims."""
    links = read(R/'evidence/re2g_links.tsv.gz')
    genes = set(links.gene_id.str.split('.').str[0]) | set(chains.tf_gene_id)
    quant = {}
    source = B/'foodie_three_cell_20261020/resources_v2/prepared'
    hashes = {}
    for rep in ['rep1', 'rep2']:
        p = source/f'K562.{rep}.transcripts.tsv'; hashes[str(p)] = sha(p)
        f = read(p); f = f[f.gene_id.isin(genes)]
        for row in f.itertuples():
            tid = row.transcript_id.split('.')[0]
            x = quant.setdefault(tid, dict(gene_id=row.gene_id, gene_name=row.gene_name))
            assert rep+'_TPM' not in x
            x.update({rep+'_TPM': row.tpm, rep+'_transcript_id': row.transcript_id})
    annotations = {}; gtf = Path('/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.annotation.gtf')
    for line in gtf.open():
        if line.startswith('#'):
            continue
        a = line.rstrip().split('\t')
        if a[2] != 'transcript':
            continue
        attr = dict(re.findall(r'(\w+) "([^"]*)"', a[8])); gid = attr.get('gene_id', '').split('.')[0]
        if gid not in genes:
            continue
        tid = attr['transcript_id']; s, e = int(a[3])-1, int(a[4])
        annotations[tid.split('.')[0]] = dict(gene_id=gid, gene_name=attr.get('gene_name'),
            chrom=a[0], transcript_id=tid, strand=a[6], tss0=s if a[6] == '+' else e-1,
            start0=s, end0=e, transcript_type=attr.get('transcript_type'),
            tags=';'.join(re.findall(r'tag "([^"]*)"', a[8])))
    rows = []
    for tid in sorted(set(quant) | set(annotations)):
        x = dict(annotations.get(tid, {}), **quant.get(tid, {}), stable_transcript_id=tid)
        x['expression_status'] = 'measured' if tid in quant else 'not_in_quantification_NA_not_zero'
        x['version_match'] = ('exact' if tid in quant and all(x.get(rep+'_transcript_id') == x.get('transcript_id') for rep in ['rep1','rep2']) else
                              'stable_ID_only_version_difference' if tid in quant and tid in annotations else 'missing_annotation_or_quantification')
        rows.append(x)
    tx = pd.DataFrame(rows); write(R/'evidence/all_linked_gene_transcripts.tsv.gz', tx)
    context = links.merge(tx, on='gene_id', how='left', validate='many_to_many')
    context['variant_start0'] = context.variant_key.str.split(':').str[1].astype(int)-1
    context['variant_TSS_distance_genomic'] = context.variant_start0-number(context.tss0)
    context['variant_TSS_distance_transcription'] = context.variant_TSS_distance_genomic*np.where(context.strand.eq('+'), 1, -1)
    write(R/'evidence/CRE_gene_transcript_context.tsv.gz', context)
    meta = json.loads((B/'agent_ai_cre_test_20261106/evidence/re2g_metadata.json').read_text())
    p = B/'foodie_three_cell_20261020/resources_v2/input/ENCFF976OKL.bed.gz'
    assert meta['assembly'] == 'GRCh38' and meta['status'] == 'released'
    assert any('DNaseOnly' in a for a in meta['aliases'])
    assert hashlib.md5(p.read_bytes()).hexdigest() == meta['md5sum']
    save(R/'metadata/CRE_VALIDATION.json', dict(re2g_metadata=meta, publisher_MD5_verified=True,
        source_metadata='cached verified ENCODE metadata; no fresh retrieval', linked_targets=links.gene_id.nunique(),
        TF_and_target_genes=len(genes), transcript_rows=len(tx), context_rows=len(context),
        transcript_version_counts=tx.version_match.value_counts().to_dict(), quantification_hashes=hashes,
        gtf_sha256=json.loads((R/'metadata/audit.json').read_text())['gtf_sha256'],
        CAGE='Not uniformly recounted; no same-strand quantitative CAGE claim'))


def main():
    assert not (R/'small/COMPLETE.json').exists(), 'Do not overwrite a completed analysis'
    frozen = json.loads((R/'metadata/frozen_sources.json').read_text())
    for p, expected in frozen.items():
        assert sha(p) == expected, p
    extra_paths = [B/'cs210_opentargets_20261105/reports/all210_OT_comparison.tsv',
        B/'foodie_erythroid14_projection_20261022/results/input_manifest.json',
        B/'TK1_TNPO1_direction_transcript_20261105/rs34651_sensitivity/comparison/summary.json',
        B/'rs2072596_reference_qc_rerun_20261029/attempt2/comparison/summary.json',
        Path('/__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt')]
    for rsid, traits in [('rs187500777', ['RC','RP','MCV']), ('rs529511141', ['MCH','MCV'])]:
        extra_paths.extend(B/f'{rsid}_finemap_20261105'/t/'comparison/summary.json' for t in traits)
    extra = {str(p): sha(p) for p in extra_paths}
    save(R/'metadata/additional_collection_sources.json', extra)
    ai = audit_ai(); genetics = audit_genetics(); chains = build_chains(ai, genetics)
    transcript_context(chains)
    old = read(OLD/'small/all_210_evidence.tsv')
    out = old.merge(ai, on='variant_key', how='left', validate='one_to_one').merge(genetics, on='variant_key', how='left', validate='one_to_one')
    assert out[old.columns].equals(old) and len(out) == 210
    tier_order = ['priority_supported_sensitivity','high_PIP_stability_or_AI_context_pending','moderate_genetics_followup','functional_exploration_low_PIP','not_jointly_supported']
    rank = {x: i for i, x in enumerate(tier_order)}
    best = chains.assign(rank=chains.tier.map(rank)).sort_values('rank').drop_duplicates('variant_key').set_index('variant_key')
    out['new_chain_tier'] = out.variant_key.map(best.tier).fillna('no_eligible_TF_gene_chain')
    out['new_AI_measurement_status'] = np.where(out.chorus_completed.fillna(False), 'fresh_Chorus_complete', 'unsupported_non_SNV')
    ot = read(B/'cs210_opentargets_20261105/reports/all210_OT_comparison.tsv')
    cols = ['variant_key']+[c for c in ot if c.startswith('OT_')]
    out = out.merge(ot[cols], on='variant_key', how='left', validate='one_to_one')
    out['OT_source_state'] = 'cached_20261105_not_fresh_query; tissue_and_signal_limits_retained'
    write(R/'small/all210_evidence_overlay.tsv', out)
    for p, expected in frozen.items():
        assert sha(p) == expected, p
    for p, expected in extra.items():
        assert sha(p) == expected, p
    complete = dict(variants=len(out), scored_SNVS=int(out.chorus_completed.fillna(False).sum()),
        unsupported_non_SNVS=17, component_chain_rows=len(chains),
        tier_counts=out.new_chain_tier.value_counts().to_dict(),
        primary_AI_gate_variants=int(ai.chorus_primary_gate.sum()), secondary_AI_gate_variants=int(ai.chorus_secondary_gate.sum()),
        all_frozen_sources_unchanged=len(frozen), all_original_210_columns_preserved=True,
        source_scope='210 multi-member credible-set footprint candidates only',
        no_new_experiments=True, original_QC_overwritten=False,
        limitations=['One checkpoint/model', 'Selected ChIP collection only', 'No full 210 regional LD reanalysis',
                     'No uniform strand-aware CAGE recount', 'No complete chain experimentally validated'])
    save(R/'small/COMPLETE.json', complete)
    print(json.dumps(complete, indent=2), flush=True)


if __name__ == '__main__':
    main()
