#!/usr/bin/env python3
"""Separate genetic ascertainment losses from matching constraints; diagnostics only."""
import argparse
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd

from assess_mch_cre_ld_feasibility import BASE, NETWORK, OLD, read, save, sha, write_json, mutation

SOURCE = BASE / 'mch_dnase_exchangeability_20261102'
GENOME = BASE / 'foodie_genomewide_background_20261021'
FACTORS = ['profile', 'substitution', 'maf', 'gc51', 'binding']
LIMITS = {'maf': .02, 'gc51': 2/51, 'binding': .1}


def count(mask, ld, chrom):
    return dict(snps=int(mask.sum()), ld_groups=int(np.unique(ld[mask]).size),
                chromosomes=int(np.unique(chrom[mask]).size))


def combine(masks, omit=()):
    selected = [value for name, value in masks.items() if name not in omit]
    return np.logical_and.reduce(selected) if selected else np.ones(len(next(iter(masks.values()))), bool)


def main(out):
    out.mkdir(parents=True, exist_ok=False)
    inputs = {}

    def track(path):
        inputs[str(path)] = sha(path)
        return path

    def verified_file(folder, name):
        receipt = json.loads(track(folder/'COMPLETE.json').read_text())
        assert sha(track(folder/name)) == receipt['outputs'][name]
        return folder/name

    events = read(track(SOURCE/'motif/audit_v2/target_identity.tsv'))
    events = events.loc[events.nonzero_modulation & events.positive_pwm_binding]
    assert len(events) == 4 and events.target.nunique() == 3
    previous = read(verified_file(SOURCE/'motif/results', 'motif_expansion_feasibility.tsv'),
                    dtype={'ld_threshold': str})
    programs = read(track(NETWORK/'programs.tsv')).set_index('human_tf_symbols')
    parts = []
    for c in range(1, 23):
        folder = GENOME/'prepared'/f'chr{c}'
        v = read(verified_file(folder, 'variants.tsv.gz'))
        ld = read(verified_file(GENOME/'ld'/f'chr{c}', 'variant_units.tsv.gz')).set_index('variant_key')
        for threshold in ['0.1', '0.2']:
            v['ld_'+threshold] = v.variant_key.map(ld['unit_r2_'+threshold])
            assert v['ld_'+threshold].notna().all()
        parts.append(v)
    variants = pd.concat(parts).set_index('variant_key')
    a = read(verified_file(GENOME/'annotations/MCH', 'annotated_gwas.tsv.gz')).set_index('variant_key')
    annotation_source = track(GENOME/'annotations/MCH/inputs.json')
    old = read(track(OLD/'prepared/accessible_variants.tsv.gz')).set_index('variant_key')
    regions = read(track(OLD/'prepared/regions.tsv'))
    regions['chrom'] = 'chr'+regions.chrom.astype(str)
    cres = read(track(BASE/'mch_cre_ld_feasibility_20261102/noncoding/results/cre_inventory.tsv.gz'))
    funnels, factorial, ablations, ceilings, distances, detail, nearest, checks = [], [], [], [], [], [], [], []
    target_meta = []
    for program, events_program in events.groupby('program', sort=False):
        index = int(programs.loc[program, 'program_index'])
        scores = read(verified_file(SOURCE/'motif/results', f'p{index:04d}_scores.tsv.gz'))
        assert scores.variant_key.is_unique and len(scores) == 172426
        d = variants.loc[scores.variant_key].reset_index()
        ann = a.loc[d.variant_key].reset_index()
        assert d.variant_key.equals(scores.variant_key) and ann.variant_key.equals(scores.variant_key)
        assert d.K562_SNP_DNase.all()
        # Scored membership is the prior, hash-verified K562 noncoding universe.
        d['maf'], d['gc51'], d['binding'] = ann.maf.to_numpy(), d.gc_fraction, scores.binding_fraction
        chrom_codes = pd.factorize(d.chrom)[0]
        substitution = np.array([mutation(r, alt) for r, alt in zip(d.ref, d.alt)])
        position = pd.Series(d.index, index=d.variant_key)
        for event in events_program.itertuples():
            i = int(position[event.target])
            assert abs(scores.modulation.iloc[i]) > 1e-12
            np.testing.assert_allclose(scores.modulation.iloc[i], event.modulation, atol=1e-12)
            target_meta.append(dict(program=program, method=event.method, target=event.target,
                rsid=event.rsid, maf=d.maf.iloc[i], gc51=d.gc51.iloc[i], binding=d.binding.iloc[i],
                modulation=event.modulation, pip=event.source_target_pip))
            pcol, scol = (('finemap_pip', 'finemap_pip_status') if event.method == 'FINEMAP'
                           else ('gctb_PIP', 'gctb_pip_status'))
            pip = ann[pcol].to_numpy(float)
            status = ann[scol].to_numpy()
            qc = status == 'observed_qc_passed'
            unknown = status == 'not_assessed_or_unmatched'
            failed = ~(qc | unknown)
            assert qc[i] and pip[i] >= .1
            assert np.isnan(pip[unknown]).all()
            pools = {'all_reference_qc': np.ones(len(d), bool), 'qc_observed': qc,
                     'qc_low_pip_le001': qc & (pip <= .01), 'qc_above001': qc & (pip > .01),
                     'unmeasured_or_unmatched': unknown, 'measured_qc_failed_or_invalid': failed}
            delta = {col: np.abs(d[col].to_numpy()-d[col].iloc[i]) for col in LIMITS}
            conditions = {'profile': scores.selected_motif_id.eq(scores.selected_motif_id.iloc[i]).to_numpy(),
                          'substitution': substitution == substitution[i]}
            conditions.update({col: delta[col] <= limit+1e-12 for col, limit in LIMITS.items()})
            finite = np.isfinite(d[['maf', 'gc51', 'binding']].to_numpy()).all(axis=1)
            locus = old.loc[event.target, 'locus_id']
            spans = regions.loc[regions.locus_id.eq(locus), ['chrom', 'start', 'end']]
            tc = cres.loc[cres.chrom.eq(d.chrom.iloc[i]) & cres.start.le(d.pos0.iloc[i]) & cres.end.gt(d.pos0.iloc[i])]
            spans = pd.concat([spans, tc[['chrom', 'start', 'end']]])
            outside_region = np.ones(len(d), bool)
            for span in spans.itertuples():
                outside_region &= ~(d.chrom.eq(span.chrom) & d.pos0.ge(span.start) & d.pos0.lt(span.end)).to_numpy()
            for threshold in ['0.1', '0.2']:
                ld = pd.factorize(d['ld_'+threshold])[0]
                outside_ld = ld != ld[i]
                for domain in ['DNase', 'FOODIE']:
                    accessible = scores.joint_DNase.to_numpy() & finite
                    if domain == 'FOODIE': accessible &= scores.joint_FOODIE.to_numpy()
                    for exclusion in ['cross_chromosome', 'distinct_ld_and_locus']:
                        prefix = dict(program=program, method=event.method, target=event.target, rsid=event.rsid,
                                      ld_threshold=threshold, domain=domain, exclusion=exclusion)
                        cross = d.chrom.ne(d.chrom.iloc[i]).to_numpy() if exclusion == 'cross_chromosome' else np.ones(len(d), bool)
                        base = accessible & outside_region & outside_ld & cross
                        # Both orderings preserve the same endpoint, but locate genetic loss at different stages.
                        for pool_name in ['qc_observed', 'qc_low_pip_le001']:
                            for ordering in ['genetic_first', 'matching_first']:
                                stages = [('reference_qc_noncoding_universe', np.ones(len(d), bool)),
                                          ('domain_accessible_and_finite', accessible),
                                          ('outside_target_ld_and_region', outside_ld & outside_region),
                                          ('chromosome_exclusion', cross)]
                                genetic = [('method_measurement_qc_and_pip', pools[pool_name])]
                                match = list(conditions.items())
                                stages += genetic+match if ordering == 'genetic_first' else match+genetic
                                mask = np.ones(len(d), bool)
                                for step, (name, keep) in enumerate(stages):
                                    mask &= keep
                                    funnels.append(dict(**prefix, pool=pool_name, ordering=ordering,
                                                        step=step, stage=name, **count(mask, ld, chrom_codes)))
                        # All 32 intersections expose interaction effects; leave-one-out alone can conceal them.
                        for bits in range(32):
                            omit = [name for j, name in enumerate(FACTORS) if not bits & (1 << j)]
                            mask = base & combine(conditions, omit)
                            active = ';'.join(name for name in FACTORS if name not in omit)
                            for pool_name, pool in pools.items():
                                row = dict(**prefix, pool=pool_name, subset_bits=bits, active_constraints=active,
                                           **count(mask & pool, ld, chrom_codes))
                                factorial.append(row)
                                if len(omit) <= 2:
                                    ablations.append(dict(**prefix, pool=pool_name, omitted=';'.join(omit) or 'none',
                                                          **count(mask & pool, ld, chrom_codes)))
                        full = base & combine(conditions)
                        counts = {name: count(full & pool, ld, chrom_codes) for name, pool in pools.items()}
                        upper = count(full & (pools['qc_low_pip_le001'] | unknown), ld, chrom_codes)
                        ceilings.append(dict(**prefix, **{name+'_'+metric: value for name, stats in counts.items()
                                                        for metric, value in stats.items()},
                            unknown_measured_low_pip_upper_bound_ld=upper['ld_groups'],
                            unknown_measured_low_pip_upper_bound_snps=upper['snps']))
                        for pool_name in ['qc_observed', 'qc_low_pip_le001']:
                            reference = previous.loc[previous.program.eq(program) & previous.method.eq(event.method)
                                & previous.target.eq(event.target) & previous.ld_threshold.eq(threshold)
                                & previous.domain.eq(domain) & previous.exclusion.eq(exclusion) & previous.pool.eq(pool_name)]
                            assert len(reference) == 1
                            for old_col, new_col in [('controls', 'snps'), ('control_ld', 'ld_groups'), ('control_chromosomes', 'chromosomes')]:
                                assert int(reference.iloc[0][old_col]) == counts[pool_name][new_col], (prefix, pool_name)
                            checks.append(dict(**prefix, pool=pool_name, reproduced=True))
                        for j in np.flatnonzero(full):
                            detail.append(dict(**prefix, control=d.variant_key.iloc[j], control_rsid=d.rsid.iloc[j],
                                control_ld=d['ld_'+threshold].iloc[j], control_chrom=d.chrom.iloc[j],
                                source_status=status[j], raw_pip=pip[j],
                                inside_selected_region=ann.inside_selected_region.iloc[j],
                                maf=d.maf.iloc[j], gc51=d.gc51.iloc[j], binding=d.binding.iloc[j],
                                gctb_rhat=ann.gctb_GelmanRubin_R.iloc[j], gctb_skeptical=ann.gctb_skeptical.iloc[j],
                                gctb_af_difference=ann.gctb_af_difference.iloc[j]))
                        # Required radii are diagnostic lower bounds, NOT adopted relaxed thresholds.
                        for pool_name in ['qc_low_pip_le001', 'qc_observed', 'unmeasured_or_unmatched', 'all_reference_qc']:
                            for feature in [*LIMITS, 'joint_minimax_factor']:
                                if feature == 'joint_minimax_factor':
                                    eligible = base & pools[pool_name] & conditions['profile'] & conditions['substitution']
                                    distance = np.maximum.reduce([delta[col]/limit for col, limit in LIMITS.items()])
                                else:
                                    eligible = base & pools[pool_name] & combine(conditions, [feature])
                                    distance = delta[feature]
                                ids = np.flatnonzero(eligible)
                                order = ids[np.argsort(distance[ids], kind='stable')]
                                choices = {}
                                for j in order:
                                    choices.setdefault(ld[j], j)
                                nearest_ids = list(choices.values())
                                for need in [5, 20]:
                                    radius = float(distance[nearest_ids[need-1]]) if len(nearest_ids)>=need else np.nan
                                    distances.append(dict(**prefix, pool=pool_name, varying=feature, required_ld=need,
                                        available_ld=len(nearest_ids), required_radius=radius,
                                        frozen_radius=LIMITS.get(feature, 1.), threshold_changed=False))
                                if feature == 'joint_minimax_factor':
                                    for rank, j in enumerate(nearest_ids[:20], 1):
                                        nearest.append(dict(**prefix, pool=pool_name, rank=rank,
                                            control=d.variant_key.iloc[j], control_ld=d['ld_'+threshold].iloc[j],
                                            source_status=status[j], raw_pip=pip[j], minimax_factor=float(distance[j]),
                                            **{name+'_difference': delta[name][j] for name in LIMITS}))
        print('DONE', program, flush=True)
    tables = {'funnel.tsv': funnels, 'factorial_counts.tsv': factorial, 'constraint_ablations.tsv': ablations,
              'coverage_ceiling.tsv': ceilings, 'required_matching_radii.tsv': distances,
              'fully_matched_status_detail.tsv.gz': detail, 'nearest_ld_diagnostics.tsv.gz': nearest,
              'previous_result_reproduction.tsv': checks, 'target_properties.tsv': target_meta}
    for name, records in tables.items(): save(pd.DataFrame(records), out/name)
    assert len(checks) == 64 and len(ceilings) == 32 and len(factorial) == 6144
    assert all(sha(p)==digest for p, digest in inputs.items())
    write_json(out/'summary.json', dict(inputs=inputs, script_sha256=sha(__file__), targets=len(events),
        unique_variants=events.target.nunique(), prior_rows_reproduced=len(checks),
        old_inputs_unchanged=True, frozen_thresholds_changed=False, pip_imputation=False,
        genetic_source_receipt=str(annotation_source),
        inference='Diagnostic counts and counterfactual upper bounds only. Unknown PIPs are not assigned values.'))
    write_json(out/'COMPLETE.json', dict(outputs={p.name: sha(p) for p in out.iterdir() if p.is_file()}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    main(parser.parse_args().out)
