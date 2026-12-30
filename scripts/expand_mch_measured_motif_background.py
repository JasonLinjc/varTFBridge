#!/usr/bin/env python3
"""Expand measured motif controls; feasibility diagnostics, never enrichment P values."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from assess_mch_cre_ld_feasibility import (
    BASE, NETWORK, OLD, GTF, coding_mask, mutation, read, save, sha, smd,
    verify, write_json,
)
from genomewide_background_common import PFMS, tracks
from run_motif_perturbation_pilot import load_pwms, score_batch, score_scalar
from calibrate_motif_spatial_null import contains

GENOME = BASE / 'foodie_genomewide_background_20261021'
PREVIOUS = BASE / 'mch_cre_ld_feasibility_20261102/noncoding/results'


def main(out):
    out.mkdir(parents=True, exist_ok=False)
    inputs = {}

    def track(path):
        inputs[str(path)] = sha(path)
        return path

    frozen = read(track(PREVIOUS / 'motif_event_feasibility.tsv'))
    events = frozen.drop_duplicates(['program', 'method', 'target'])
    assert len(events) == 6 and events.target.nunique() == 5
    parts, seqs = [], []
    for chromosome in range(1, 23):
        prep = GENOME / 'prepared' / f'chr{chromosome}'
        ld = GENOME / 'ld' / f'chr{chromosome}'
        for folder, names in [(prep, ['variants.tsv.gz', 'sequences.npy']),
                              (ld, ['variant_units.tsv.gz'])]:
            receipt = json.loads(track(folder / 'COMPLETE.json').read_text())
            for name in names:
                assert sha(track(folder / name)) == receipt['outputs'][name]
        v = read(prep / 'variants.tsv.gz')
        units = read(ld / 'variant_units.tsv.gz').set_index('variant_key')
        for threshold in ('0.1', '0.2'):
            v['ld_' + threshold] = v.variant_key.map(units['unit_r2_' + threshold])
            assert v['ld_' + threshold].notna().all()
        parts.append(v)
        seqs.append(np.load(prep / 'sequences.npy'))
    data = pd.concat(parts, ignore_index=True)
    sequences = np.concatenate(seqs)
    assert len(data) == len(sequences) and data.variant_key.is_unique
    annotation_path = GENOME / 'annotations/MCH/annotated_gwas.tsv.gz'
    receipt = json.loads(track(annotation_path.parent / 'COMPLETE.json').read_text())
    assert sha(track(annotation_path)) == receipt['outputs'][annotation_path.name]
    track(annotation_path.parent / 'inputs.json')
    annotation = read(annotation_path).set_index('variant_key')
    assert annotation.index.is_unique
    for col in ['maf', 'finemap_pip', 'finemap_pip_status', 'gctb_PIP',
                'gctb_pip_status', 'inside_selected_region', 'locus_id']:
        data[col] = data.variant_key.map(annotation[col])
    data['hg38_chrom'] = data.chrom.str.removeprefix('chr')
    data['hg38_pos'] = data.pos0 + 1
    track(GTF)
    excluded = coding_mask(data)
    status_rows = []
    for method, status, pip in [('FINEMAP', 'finemap_pip_status', 'finemap_pip'),
                               ('GCTB', 'gctb_pip_status', 'gctb_PIP')]:
        for label, mask in [('all_cells', np.ones(len(data), bool)),
                            ('K562_accessible', data.K562_SNP_DNase.to_numpy()),
                            ('K562_noncoding', data.K562_SNP_DNase.to_numpy() & ~excluded)]:
            for state, g in data.loc[mask].groupby(status, dropna=False):
                status_rows.append(dict(method=method, domain=label, status=state,
                                        variants=len(g), raw_pip_le001=int(g[pip].le(.01).sum())))
    save(pd.DataFrame(status_rows), out / 'source_coverage.tsv')
    keep = data.K562_SNP_DNase.to_numpy() & ~excluded
    sequences = sequences[keep]
    data = data.loc[keep].reset_index(drop=True)
    data['gc51'] = data.gc_fraction
    for i in sorted({0, len(data)//2, len(data)-1}):
        seq = str(sequences[i])[25:76]
        assert len(seq) == 51 and set(seq) <= set('ACGT')
        np.testing.assert_allclose(data.gc51.iloc[i], (seq.count('C')+seq.count('G'))/51)
    assert set(events.target) <= set(data.variant_key)
    indices = pd.Series(data.index, index=data.variant_key)
    substitution = np.array([mutation(r, a) for r, a in zip(data.ref, data.alt)])
    dnase, footprints = tracks()
    track(NETWORK / 'dnase_receipt.json')
    track(BASE / 'foodie_three_cell_20261020/input/K562_NDR_Called_Footprints.bed')
    programs = read(track(NETWORK / 'programs.tsv'))
    programs = programs.loc[programs.human_tf_symbols.isin(events.program)]
    pwms = load_pwms(track(PFMS), set(';'.join(programs.motif_ids).split(';')))
    old = read(track(OLD / 'prepared/accessible_variants.tsv.gz'), dtype={'hg38_chrom': str})
    regions = read(track(OLD / 'prepared/regions.tsv'))
    old_inventory = read(track(PREVIOUS / 'cre_inventory.tsv.gz'))
    summaries, matches, choices, score_checks = [], [], [], []
    for program in programs.itertuples():
        best = np.zeros((len(data), 6))
        maximum = np.full(len(data), -1.)
        binding = np.zeros(len(data))
        chosen = np.full(len(data), '', object)
        for motif in sorted(program.motif_ids.split(';')):
            pwm = pwms[motif]
            score = np.vstack([score_batch(sequences[i:i+5000].tolist(),
                               data.alt.iloc[i:i+5000].tolist(), pwm)
                               for i in range(0, len(data), 5000)])
            for i in sorted({0, len(data)//2, len(data)-1}):
                np.testing.assert_allclose(score[i], score_scalar(str(sequences[i]),
                                           data.alt.iloc[i], pwm), atol=1e-10, rtol=0)
            use = np.abs(score[:, 3]) > maximum + 1e-12
            best[use], maximum[use], chosen[use] = score[use], np.abs(score[use, 3]), motif
            binding[use] = np.maximum(score[use, 0], score[use, 1])/pwm.max(axis=1).sum()
        old_folder = OLD / 'shards' / f'p{program.program_index:04d}'
        receipt = json.loads(track(old_folder / 'COMPLETE.json').read_text())
        old_path = old_folder / receipt['attempt'] / 'program_scores.tsv.gz'
        assert sha(track(old_path)) == receipt['outputs']['program_scores.tsv.gz']
        old_scores = read(old_path).set_index('variant_key')
        for key in events.loc[events.program.eq(program.human_tf_symbols), 'target'].unique():
            i = int(indices[key])
            expected = old_scores.loc[key]
            assert chosen[i] == expected.selected_motif_id
            np.testing.assert_allclose([best[i, 3], best[i, 4], binding[i]],
                [expected.modulation, expected.center_offset, expected.binding_fraction], atol=1e-10, rtol=0)
            old_row = old.set_index('variant_key').loc[key]
            np.testing.assert_allclose([data.maf.iloc[i], data.gc51.iloc[i]],
                                      [old_row.maf, old_row.gc51], atol=1e-10, rtol=0)
            score_checks.append(dict(program=program.human_tf_symbols, target=key,
                selected_motif_id=chosen[i], modulation=best[i, 3], binding_fraction=binding[i],
                target_score_reproduced=True, maf_gc_reproduced=True))
        hit = np.zeros(len(data), bool)
        food = np.zeros(len(data), bool)
        for chrom, g in data.groupby('chrom'):
            ii = g.index.to_numpy()
            pos, center = g.pos0.to_numpy(), g.pos0.to_numpy()+best[ii, 4]
            hit[ii] = dnase['K562'].contains(chrom, pos) & dnase['K562'].contains(chrom, center)
            food[ii] = footprints['K562'].contains(chrom, pos) & footprints['K562'].contains(chrom, center)
        feature = np.column_stack([data.maf, data.gc51, binding])
        scale = np.array([.02, 2/51, .1])
        save(pd.DataFrame(dict(variant_key=data.variant_key, selected_motif_id=chosen,
            modulation=best[:, 3], binding_fraction=binding, center_offset=best[:, 4],
            joint_DNase=hit, joint_FOODIE=food)), out / f'p{program.program_index:04d}_scores.tsv.gz')
        for method, rows in events.loc[events.program.eq(program.human_tf_symbols)].groupby('method'):
            pip_col, status_col = (('finemap_pip', 'finemap_pip_status') if method == 'FINEMAP'
                                   else ('gctb_PIP', 'gctb_pip_status'))
            pip = data[pip_col].to_numpy(dtype=float)
            qc = data[status_col].eq('observed_qc_passed').to_numpy()
            assert np.isfinite(pip[qc]).all() and ((pip[qc]>=0)&(pip[qc]<=1)).all()
            targets = indices.loc[rows.target].to_numpy(dtype=int)
            target_chroms = set(data.chrom.iloc[targets])
            old_loci = set(old.loc[old.variant_key.isin(rows.target), 'locus_id'])
            excluded_spans = regions.loc[regions.locus_id.isin(old_loci)].copy()
            excluded_spans['chrom'] = 'chr' + excluded_spans.chrom.astype(str)
            # Include any CRE spanning a target even outside the original locus bounds.
            target_cre = old_inventory.loc[np.logical_or.reduce([
                old_inventory.chrom.eq(data.chrom.iloc[i]) &
                old_inventory.start.le(data.pos0.iloc[i]) & old_inventory.end.gt(data.pos0.iloc[i])
                for i in targets])]
            spans = pd.concat([excluded_spans[['chrom', 'start', 'end']],
                               target_cre[['chrom', 'start', 'end']]], ignore_index=True)
            excluded_span = np.zeros(len(data), bool)
            for chrom, g in data.groupby('chrom'):
                intervals = spans.loc[spans.chrom.eq(chrom), ['start', 'end']].to_numpy()
                # contains expects sorted merged intervals: use a direct union over few spans.
                for start, end in intervals:
                    excluded_span[g.index] |= (g.pos0.ge(start) & g.pos0.lt(end)).to_numpy()
            for threshold in ('0.1', '0.2'):
                ld = data['ld_' + threshold].to_numpy()
                target_lds = set(ld[targets])
                for pool in ('qc_observed', 'qc_low_pip_le001'):
                    for domain in ('DNase', 'FOODIE'):
                        base = qc & hit & np.isfinite(feature).all(axis=1)
                        if pool == 'qc_low_pip_le001':
                            base &= pip <= .01
                        if domain == 'FOODIE':
                            base &= food
                        for exclusion in ('cross_chromosome', 'distinct_ld_and_locus'):
                            eligible = base & ~np.isin(ld, list(target_lds)) & ~excluded_span
                            if exclusion == 'cross_chromosome':
                                eligible &= ~data.chrom.isin(target_chroms).to_numpy()
                            for row in rows.itertuples():
                                i = int(indices[row.target])
                                target_ok = bool(qc[i] and pip[i]>=.1 and hit[i] and food[i])
                                mask = eligible & (chosen==chosen[i]) & (substitution==substitution[i])
                                mask &= (np.abs(feature-feature[i]) <= scale+1e-12).all(axis=1)
                                ids = np.flatnonzero(mask) if target_ok else np.array([], int)
                                prefix = dict(program=program.human_tf_symbols, method=method,
                                    target=row.target, ld_threshold=threshold, pool=pool,
                                    domain=domain, exclusion=exclusion)
                                groups = {}
                                distance = np.sum(((feature[ids]-feature[i])/scale)**2, axis=1)
                                for j in ids[np.argsort(distance, kind='stable')]:
                                    groups.setdefault(ld[j], j)
                                selected = np.array(list(groups.values())[:20], dtype=int)
                                record = dict(**prefix, previous_target_pip=row.target_pip,
                                    source_target_pip=pip[i], source_target_status=data[status_col].iloc[i],
                                    target_eligible=target_ok, target_ld=ld[i], target_chrom=data.chrom.iloc[i],
                                    eligible_pool_snps=int(eligible.sum()), controls=len(ids),
                                    control_ld=len(groups), control_chromosomes=data.chrom.iloc[ids].nunique(),
                                    selected_ld_groups=len(selected), max_single_snp_weight=1/len(selected) if len(selected) else np.nan,
                                    max_control_chromosome_weight=np.nan, max_abs_smd=np.nan)
                                if len(selected):
                                    balance = smd(feature[[i]], feature[selected], feature[eligible])
                                    record.update(max_abs_smd=float(balance.max()),
                                        max_control_chromosome_weight=float(data.chrom.iloc[selected].value_counts().max()/len(selected)))
                                    for name, value in zip(['maf', 'gc51', 'binding'], balance):
                                        record['smd_' + name] = value
                                record['screen_pass'] = bool(len(groups)>=5 and record['max_abs_smd']<=.2)
                                summaries.append(record)
                                for j in ids:
                                    assert qc[j] and np.isfinite(pip[j]) and ld[j] not in target_lds and not excluded_span[j]
                                    if pool == 'qc_low_pip_le001': assert pip[j] <= .01
                                    matches.append(dict(**prefix, control=data.variant_key.iloc[j],
                                        control_ld=ld[j], control_chrom=data.chrom.iloc[j], control_pip=pip[j],
                                        control_pip_status=data[status_col].iloc[j], modulation=best[j, 3]))
                                for j in selected:
                                    choices.append(dict(**prefix, control=data.variant_key.iloc[j],
                                        control_ld=ld[j], control_chrom=data.chrom.iloc[j], weight=1/len(selected),
                                        control_pip=pip[j], control_pip_status=data[status_col].iloc[j]))
        print('PROGRAM_DONE', program.human_tf_symbols, len(data), flush=True)
    summary = pd.DataFrame(summaries)
    assert len(summary) == 96
    save(summary, out / 'motif_expansion_feasibility.tsv')
    save(pd.DataFrame(matches), out / 'motif_all_matches.tsv.gz')
    save(pd.DataFrame(choices), out / 'motif_selected_controls.tsv.gz')
    save(pd.DataFrame(score_checks), out / 'target_score_checks.tsv')
    if choices:
        selected = pd.DataFrame(choices)
        save(selected.groupby(['method', 'ld_threshold', 'pool', 'domain', 'exclusion', 'control'])
             .agg(target_events=('target', 'size')).reset_index(), out / 'control_reuse.tsv.gz')
    assert all(sha(p) == digest for p, digest in inputs.items())
    write_json(out / 'summary.json', dict(inputs=inputs, script_sha256=sha(__file__),
        old_inputs_unchanged=True, variants=len(data), events=len(events), rows=len(summary),
        target_score_checks=len(score_checks), claim='Feasibility only, not calibrated P/FDR.',
        genetic_source_receipt=str(annotation_path.parent / 'inputs.json'),
        gctb_warning='Per-SNP QC is not proof of genome-wide fit validity; retain original global-fit warnings.'))
    write_json(out / 'COMPLETE.json', dict(outputs={p.name: sha(p) for p in out.iterdir() if p.is_file()}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    main(parser.parse_args().out)
