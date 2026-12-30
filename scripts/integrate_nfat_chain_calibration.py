#!/usr/bin/env python3
"""Append evidence and audit outcome-blind, chromosome-held-out rematching."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from genomewide_background_common import PFMS, tracks
from inspect_nfatc3_pilot_backgrounds import measure, deletion_checks, ld_bound
from run_motif_perturbation_pilot import load_pwms, score_batch, MAF_BINS

KEY = '21:34908600:T>C'
MOTIF = 'MA0625.3'
BASE = Path('/__vartfbridge__/work/varTFBridge')


def read(path, **kwargs):
    return pd.read_csv(path, sep='\t', low_memory=False, **kwargs)


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def stable(key):
    return hashlib.sha256(('nfat-rematching-v1:' + key).encode()).hexdigest()


def method_pool(frame, method, subset, keep_wide=False):
    f = frame.copy()
    prefix, pip = ('finemap', 'finemap_pip') if method == 'FINEMAP' else ('gctb', 'gctb_PIP')
    f['own_pip'], f['own_pip_status'] = f[pip], f[prefix + '_pip_status']
    f['known_low'] = f.own_pip_status.eq('observed_qc_passed') & f.own_pip.lt(.01)
    f['unknown'] = f.own_pip_status.eq('not_assessed_or_unmatched')
    f['bad_pip'] = ~f.own_pip_status.isin(['observed_qc_passed', 'not_assessed_or_unmatched'])
    f['high'] = f.known_raw_high_pip
    assert f.loc[f.unknown, 'own_pip'].isna().all()
    eligible = ~f.high & ~f.bad_pip
    if not keep_wide:
        eligible &= ~f.wide
    if subset == 'L':
        eligible &= f.known_low
    elif subset != 'U':
        raise ValueError(subset)
    return f.loc[eligible].copy()


def matched(pool, target):
    return pool.loc[
        pool.chrom.ne(target['chrom']) & pool.chrom.ne('chr21')
        & pool.unit_id.ne(target['unit_id'])
        & pool.binding.sub(target['binding']).abs().le(.1 + 1e-12)
    ].copy()


def pseudo_targets(frame):
    f = frame.assign(order=frame.control_variant_key.map(stable))
    return f.sort_values('order').drop_duplicates('unit_id').drop(columns='order')


def backfill(chains, expression, stats):
    """Keep original columns byte-value equivalent; add independent evidence."""
    result = chains.copy()
    defaults = dict(
        nfat_evidence_review='not_assessed_in_this_audit',
        nfat_competing_tf='', nfat_expression_source='', nfat_chip_experiments='',
        nfat_chip_antibodies='', nfat_chip_scope='', nfat_chip_caveats='',
        nfat_tf_identity_exclusive='not_assessed', nfat_allelic_occupancy='not_assessed',
        nfat_calibration_status='not_assessed', nfat_calibration_records='')
    for field, value in defaults.items():
        assert field not in result
        result[field] = value
    exact = (result.variant_key.eq(KEY) & result.cell.eq('K562')
             & result.target_gene_id.eq('ENSG00000159216')
             & result.element_id.eq('chr21:34908344-34908844')
             & result.footprint_id.eq('K562_fp_0057895'))
    for tf, motif in [('NFATC3', MOTIF), ('NFATC2', 'MA0152.3')]:
        mask = exact & result.human_tf_symbols.eq(tf) & result.selected_motif_id.eq(motif)
        assert mask.sum() == 1, (tf, int(mask.sum()))
        rna = expression.loc[expression.symbol.eq(tf)].iloc[0]
        np.testing.assert_allclose(result.loc[mask, ['tf_tpm_rep1', 'tf_tpm_rep2']].to_numpy(float)[0],
                                   [rna.TPM_rep1, rna.TPM_rep2], atol=1e-9)
        result.loc[mask, 'nfat_expression_source'] = 'ENCSR000AEL;ENCFF323DEB;ENCFF485RIA;kallisto_GENCODE_V29_gene_TPM'
        result.loc[mask, 'nfat_competing_tf'] = 'NFATC2' if tf == 'NFATC3' else 'NFATC3'
        result.loc[mask, 'nfat_tf_identity_exclusive'] = 'not_established'
        result.loc[mask, 'nfat_allelic_occupancy'] = 'not_tested'
        if tf == 'NFATC3':
            result.loc[mask, 'nfat_evidence_review'] = 'preferred_TF_with_expression_and_regional_ChIP_support'
            result.loc[mask, 'nfat_chip_experiments'] = 'ENCSR670FDA;ENCSR051OUX'
            result.loc[mask, 'nfat_chip_antibodies'] = 'ENCAB872ODR:fully_characterized_IP_MS;ENCAB375FHW:partially_characterized'
            result.loc[mask, 'nfat_chip_scope'] = 'SNP_and_full_33bp_FOODIE_footprint_overlap_in_pooled_replicate_and_conservative_peaks'
            result.loc[mask, 'nfat_chip_caveats'] = 'same_2_biosamples_across_experiments;not_exclusive_motif_identity;not_allele_specific;raw_BAM_QC_not_reanalysed'
            result.loc[mask, 'nfat_calibration_status'] = 'not_formally_calibrated_coverage_gate_failed'
            result.loc[mask, 'nfat_calibration_records'] = json.dumps(stats, sort_keys=True, separators=(',', ':'))
        else:
            result.loc[mask, 'nfat_evidence_review'] = 'retained_competing_motif_hypothesis_low_but_nonzero_RNA'
            result.loc[mask, 'nfat_chip_scope'] = 'no_K562_binding_dataset_returned_in_targeted_ENCODE_query_not_evidence_of_absence'
            result.loc[mask, 'nfat_calibration_status'] = 'not_tested_do_not_transfer_NFATC3_calibration'
    pd.testing.assert_frame_equal(result[chains.columns], chains)
    return result, result.loc[exact & result.human_tf_symbols.isin(['NFATC3', 'NFATC2'])].copy()


def main(args):
    out, source = args.output, BASE / 'foodie_genomewide_background_20261021'
    out.mkdir(parents=True, exist_ok=False)
    inputs = {}
    def remember(path):
        inputs[str(path)] = digest(path)
        return path
    chain_path = remember(BASE / 'foodie_bulk_network_v1_20261021/results/chains/all_candidate_chains.tsv.gz')
    member_path = remember(BASE / 'foodie_p1_calibration_readiness_20261021/results/audited_control_membership.tsv.gz')
    expression = read(remember(args.evidence / 'K562_NFAT_expression.tsv'))
    for name in ['result_review.md', 'peak_overlap_audit.json', 'encode_experiment_audit.json']:
        remember(args.evidence / name)
    chains = read(chain_path)
    original = read(member_path)
    original = original.loc[original.target_variant_key.eq(KEY) & original.target_cell.eq('K562')
                            & original.target_trait.eq('RBCDW') & original.target_selected_motif_id.eq(MOTIF)]
    # Chunk scan: retain only the exact target stratum, never load bulk tables locally.
    annpath = source / 'annotations/RBCDW/annotated_gwas.tsv.gz'
    columns = ['variant_key', 'maf', 'match_stratum', 'finemap_pip', 'finemap_pip_status',
               'gctb_PIP', 'gctb_pip_status', 'known_raw_high_pip', 'inside_selected_region']
    target_ann = None
    for d in read(annpath, usecols=columns, chunksize=100000):
        if d.variant_key.eq(KEY).any():
            target_ann = d.loc[d.variant_key.eq(KEY)].iloc[0]
            break
    assert target_ann is not None
    ann = pd.concat([d.loc[d.match_stratum.eq(target_ann.match_stratum)]
                     for d in read(annpath, usecols=columns, chunksize=100000)], ignore_index=True)
    target_meta = read(source / 'prepared/chr21/variants.tsv.gz')
    target_meta = target_meta.loc[target_meta.variant_key.eq(KEY)].iloc[0]
    pwm = load_pwms(PFMS, {MOTIF})[MOTIF]
    dnase, _ = tracks()
    frames = []
    for chrom in range(1, 23):
        prep, ld = source / 'prepared' / f'chr{chrom}', source / 'ld' / f'chr{chrom}'
        v = read(prep / 'variants.tsv.gz')
        v = v.loc[v.variant_key.isin(ann.variant_key) & v.gc_bin.eq(target_meta.gc_bin) & v.K562_SNP_DNase].copy()
        if v.empty:
            continue
        seq = np.load(prep / 'sequences.npy', mmap_mode='r')
        scores = score_batch(seq[v.index.to_numpy()].tolist(), v.alt.tolist(), pwm)
        # Only binding and selected center are used; modulation is never ranked or tested.
        v['binding'] = np.maximum(scores[:, 0], scores[:, 1]) / pwm.max(axis=1).sum()
        v['joint_dnase'] = dnase['K562'].contains('chr' + str(chrom), v.pos0.to_numpy() + scores[:, 4])
        v = v.loc[v.joint_dnase].copy()
        u = read(ld / 'variant_units.tsv.gz').set_index('variant_key')
        b = read(ld / 'blocks.tsv')
        b = b.loc[b.threshold.eq(.1)].set_index('unit_id')
        v['unit_id'] = v.variant_key.map(u['unit_r2_0.1'])
        v['unit_r2_02'] = v.variant_key.map(u['unit_r2_0.2'])
        v['block_Mb'] = v.unit_id.map((b.end - b.start) / 1e6)
        v['wide'] = v.block_Mb.gt(10)
        frames.append(v[['variant_key', 'chrom', 'gc_fraction', 'gc_bin', 'binding',
                         'unit_id', 'unit_r2_02', 'block_Mb', 'wide']])
        print('RECONSTRUCTED', chrom, len(v), flush=True)
    f = pd.concat(frames, ignore_index=True).merge(ann, on='variant_key', validate='one_to_one')
    assert f.unit_id.notna().all() and f.block_Mb.notna().all()
    saved = read(source / 'scores' / MOTIF / 'scored_pool.tsv.gz', usecols=['variant_key', 'binding_fraction']).set_index('variant_key')
    assert f.variant_key.isin(saved.index).all(), 'Expanded source lacks previously verified scoring coverage'
    np.testing.assert_allclose(f.binding.to_numpy(), saved.loc[f.variant_key, 'binding_fraction'], atol=1e-10, rtol=0)
    f = f.rename(columns={'variant_key': 'control_variant_key'})
    target = f.loc[f.control_variant_key.eq(KEY)].iloc[0].to_dict()
    index = int(str(target['match_stratum']).split('|')[0])
    target['maf_width'] = MAF_BINS[index + 1] - MAF_BINS[index]
    all_matches = matched(f, target)
    for method in ['FINEMAP', 'GCTB']:
        old = original.loc[original.target_method.eq(method)]
        assert set(all_matches.control_variant_key) == set(old.control_variant_key)
        assert len(old) == 84 and all_matches.control_variant_key.is_unique
    f.to_csv(out / 'joint_accessible_source.tsv.gz', sep='\t', index=False)
    summary, comparisons, pseudo_rows, membership = {}, [], [], []
    for method in ['FINEMAP', 'GCTB']:
        for subset in ['U', 'L']:
            for keep_wide in [False, True]:
                label = method + '_' + subset + ('_wide_sensitivity' if keep_wide else '')
                pool = method_pool(f.loc[f.chrom.ne('chr21')], method, subset, keep_wide)
                controls = matched(pool, target)
                stats = measure(controls, target)
                summary[label] = stats
                comparisons.append(dict(comparison=label, **{k: stats[k] for k in
                    ['n', 'groups', 'chromosomes', 'known_low', 'unknown', 'balance', 'design_gate', 'parent_coverage_gate']}))
                membership.append(controls.assign(comparison=label))
                if keep_wide:
                    continue
                summary[label]['LOCO'] = deletion_checks(controls, target, 'chrom')
                summary[label]['LOGO'] = deletion_checks(controls, target, 'unit_id')
                summary[label]['LD_bound'] = ld_bound(controls, 'unit_id')
                for pseudo in pseudo_targets(controls).to_dict('records'):
                    pseudo['maf_width'] = target['maf_width']
                    reference = matched(pool, pseudo)
                    assert not reference.chrom.eq(pseudo['chrom']).any()
                    assert not reference.unit_id.eq(pseudo['unit_id']).any()
                    m = measure(reference, pseudo)
                    pseudo_rows.append(dict(comparison=label, pseudo_key=pseudo['control_variant_key'],
                        pseudo_chrom=pseudo['chrom'], pseudo_unit=pseudo['unit_id'],
                        pseudo_pip_status=pseudo['own_pip_status'], pseudo_pip=pseudo['own_pip'],
                        pseudo_inside_selected_region=pseudo['inside_selected_region'],
                        **{k: m.get(k, False) for k in ['n', 'groups', 'chromosomes', 'balance', 'design_gate', 'parent_coverage_gate']},
                        balance_failures=';'.join(m.get('failures', []))))
    assert summary['FINEMAP_U']['n'] == 49 and summary['FINEMAP_L']['n'] == 15
    assert summary['GCTB_U']['n'] == 25 and summary['GCTB_L']['n'] == 23
    # Fail closed: coverage is necessary, not sufficient for valid null inference.
    assert not any(summary[k]['parent_coverage_gate'] for k in ['FINEMAP_U', 'FINEMAP_L', 'GCTB_U', 'GCTB_L'])
    compact = {k: {x: summary[k][x] for x in ['n', 'groups', 'chromosomes', 'balance', 'parent_coverage_gate']}
               for k in ['FINEMAP_U', 'FINEMAP_L', 'GCTB_U', 'GCTB_L']}
    enriched, targeted = backfill(chains, expression, compact)
    enriched.to_csv(out / 'all_candidate_chains.evidence_v2.tsv.gz', sep='\t', index=False)
    targeted.to_csv(out / 'rs73900579_NFAT_RUNX1.chains.tsv', sep='\t', index=False)
    extra = ['chain_id'] + [c for c in enriched if c.startswith('nfat_')]
    targeted[extra].to_csv(out / 'chain_evidence_overlay.tsv', sep='\t', index=False)
    pd.DataFrame(comparisons).to_csv(out / 'background_comparison.tsv', sep='\t', index=False)
    pd.DataFrame(pseudo_rows).to_csv(out / 'pseudo_target_rematching.tsv', sep='\t', index=False)
    pd.concat(membership, ignore_index=True).to_csv(out / 'target_background_membership.tsv.gz', sep='\t', index=False)
    pseudo = pd.DataFrame(pseudo_rows)
    receipt = dict(lifecycle='completed_evidence_backfill_and_rematching_diagnostics',
        formal_calibration='not_available_coverage_failed', formal_pvalues_generated=False,
        outcome_ranks_computed=False, thresholds_changed=False, unknown_pip_imputed=False,
        total_original_chains=len(chains), updated_chain_rows=len(targeted),
        reconstructed_joint_accessible_source=len(f), original_match_exactly_reproduced=84,
        source_columns_preserved=True, target=KEY, motif=MOTIF,
        methods=summary, pseudo_targets={k: dict(n=len(g), balance_pass=int(g.balance.sum()),
            design_pass=int(g.design_gate.sum()), parent_coverage_pass=int(g.parent_coverage_gate.sum()),
            min_controls=int(g.n.min()), max_controls=int(g.n.max())) for k, g in pseudo.groupby('comparison')},
        inputs_sha256=inputs)
    # Verify original sources were not changed during processing.
    assert all(digest(path) == expected for path, expected in inputs.items())
    receipt['outputs_sha256'] = {p.name: digest(p) for p in out.iterdir() if p.is_file()}
    (out / 'COMPLETE.json').write_text(json.dumps(receipt, indent=2, allow_nan=False) + '\n')
    print(json.dumps({k: receipt[k] for k in ['lifecycle', 'formal_calibration', 'updated_chain_rows', 'pseudo_targets']}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--evidence', type=Path, required=True)
    main(parser.parse_args())
