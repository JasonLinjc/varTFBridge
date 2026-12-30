#!/usr/bin/env python3
"""Quantitative CRE matching and observable exchangeability diagnostics for MCH."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

from assess_mch_cre_ld_feasibility import (
    BASE, NETWORK, OLD, METHODS, PILOT, candidate_matrix, read, save, sha,
    smd, variants_in_intervals, write_json,
)

PREVIOUS = BASE / 'mch_cre_ld_feasibility_20261102/noncoding/results'


def signal_inventory(inventory, resources, out):
    receipt = json.loads((resources / 'signal_receipt.json').read_text())
    result = inventory.copy()
    checks = []
    for rep, accession in [(1, 'ENCFF413AHU'), (2, 'ENCFF936BDN')]:
        item = next(f for f in receipt['files'] if f['accession'] == accession)
        assert sha(item['path']) == item['sha256']
        assert item['assembly'] == 'GRCh38' and item['replicate'] == [rep]
        bw = pyBigWig.open(item['path'])
        assert bw.chroms('chr1') == 248956422
        means, coverage = [], []
        for i, row in enumerate(result.itertuples()):
            values = np.asarray(bw.values(row.chrom, row.start, row.end), dtype=float)
            assert len(values) == row.end-row.start
            finite = np.isfinite(values)
            assert (values[finite] >= 0).all()
            mean = float(values[finite].mean()) if finite.any() else np.nan
            means.append(mean)
            coverage.append(float(finite.mean()))
            if i in {0, len(result)//2, len(result)-1}:
                exact = bw.stats(row.chrom, row.start, row.end, type='mean', exact=True)[0]
                np.testing.assert_allclose(mean, np.nan if exact is None else exact, atol=1e-8, rtol=1e-7, equal_nan=True)
                checks.append(dict(replicate=rep, unit_id=row.unit_id, mean=mean,
                                   finite_fraction=coverage[-1], exact_stats_verified=True))
        bw.close()
        result[f'dnase_rep{rep}_mean'] = means
        result[f'dnase_rep{rep}_log'] = np.log2(1+np.array(means))
        result[f'dnase_rep{rep}_coverage'] = coverage
    result['dnase_eligible'] = (result.dnase_rep1_coverage.ge(.9) &
                                result.dnase_rep2_coverage.ge(.9))
    save(result, out / 'cre_signal_inventory.tsv.gz')
    save(pd.DataFrame(checks), out / 'signal_extraction_checks.tsv')
    return result


def main(resources, out):
    out.mkdir(parents=True, exist_ok=False)
    paths = [PREVIOUS / 'cre_inventory.tsv.gz', PREVIOUS / 'excluded_coding_snvs.tsv.gz',
             OLD / 'prepared/accessible_variants.tsv.gz', NETWORK / 'K562.base_edges.tsv.gz',
             NETWORK / 'modules.tsv', resources / 'signal_receipt.json']
    paths += [PREVIOUS / f'{method}_r2{threshold}_CRE_units.tsv.gz'
              for method in METHODS for threshold in ('0.1', '0.2')]
    inputs = {str(p): sha(p) for p in paths}
    signal = signal_inventory(read(paths[0]), resources, out).set_index('unit_id')
    data = read(OLD / 'prepared/accessible_variants.tsv.gz', dtype={'hg38_chrom': str})
    excluded = set(read(PREVIOUS / 'excluded_coding_snvs.tsv.gz').variant_key)
    data = data.loc[data.K562_accessible & ~data.oversized & ~data.variant_key.isin(excluded)].reset_index(drop=True)
    assert len(data) == 58492
    for method in METHODS:
        assert data[method+'_eligible_pip'].notna().equals(data[method+'_qc_eligible'])
    variant_sets = variants_in_intervals(signal.reset_index(), data)
    edges = read(NETWORK / 'K562.base_edges.tsv.gz')
    edges['cre'] = edges.chrom+':'+edges.element_start.astype(str)+'-'+edges.element_end.astype(str)
    memberships = {key: set(g.cre) for key, g in edges.groupby('human_program_id')}
    modules = read(NETWORK / 'modules.tsv')
    modules = modules.loc[modules.cell.eq('K562') & modules.base_edges.gt(0)]
    assert len(modules) == 282
    summaries, target_rows, pair_rows, support_rows = [], [], [], []
    for method in METHODS:
        for threshold in ('0.1', '0.2'):
            table = read(PREVIOUS / f'{method}_r2{threshold}_CRE_units.tsv.gz')
            for col in [c for c in signal.columns if c.startswith('dnase_')]:
                table[col] = table.unit_id.map(signal[col])
            assert table.dnase_eligible.notna().all()
            sets = {key: {i for i in variant_sets[key] if data[method+'_qc_eligible'].iloc[i]}
                    for key in table.unit_id}
            assert all(len(sets[r.unit_id]) == r.n_snps for r in table.itertuples())
            logs = table[['dnase_rep1_log', 'dnase_rep2_log']].to_numpy()
            coverage = table[['dnase_rep1_coverage', 'dnase_rep2_coverage']].to_numpy()
            valid = table.dnase_eligible.to_numpy()
            support_rows.append(dict(method=method, ld_threshold=threshold, measured_cres=len(table),
                dnase_eligible_cres=int(valid.sum()), eligible_fraction=float(valid.mean()),
                rep1_missing_cres=int(np.isnan(logs[:, 0]).sum()),
                rep2_missing_cres=int(np.isnan(logs[:, 1]).sum()),
                signal_rep_spearman=float(table.loc[valid, ['dnase_rep1_log', 'dnase_rep2_log']].corr(method='spearman').iloc[0, 1])))
            for setting in ('structural', 'link_context'):
                base_matches, base_features, base_limits, names = candidate_matrix(table, 'CRE', setting)
                diagnostic_features = np.column_stack([base_features, logs, coverage])
                diagnostic_names = names+['dnase_rep1_log', 'dnase_rep2_log',
                                         'dnase_rep1_coverage', 'dnase_rep2_coverage']
                for mode in ('previous_no_signal', 'rep1_holdout_rep2', 'both_replicates'):
                    signal_reps = [] if mode == 'previous_no_signal' else ([0] if mode == 'rep1_holdout_rep2' else [0, 1])
                    features = np.column_stack([base_features, logs[:, signal_reps], coverage[:, signal_reps]])
                    limits = np.r_[base_limits, [.5]*len(signal_reps), [.05]*len(signal_reps)]
                    matches = []
                    for i, possible in enumerate(base_matches):
                        if signal_reps:
                            possible = possible[valid[possible]] if valid[i] else np.array([], int)
                            possible = possible[(np.abs(features[possible]-features[i]) <= limits+1e-12).all(axis=1)]
                        matches.append(possible)
                    for exclusion in ('distinct_ld', 'pair_crosschromosome'):
                        for module in modules.itertuples():
                            targets = np.flatnonzero(table.unit_id.isin(memberships[module.human_program_id]))
                            target_lds = set(table.ld.iloc[targets])
                            endpoint = set().union(*(sets[table.unit_id.iloc[i]] for i in targets)) if len(targets) else set()
                            mass = float(data.loc[list(endpoint), method+'_eligible_pip'].sum())
                            prefix = dict(program=module.human_tf_symbols, program_id=module.human_program_id,
                                method=method, ld_threshold=threshold, matching=setting, signal_matching=mode,
                                control_exclusion=exclusion)
                            controls, counts, control_union = {}, {}, set()
                            for i in targets:
                                candidates = matches[i]
                                mask = ~table.ld.iloc[candidates].isin(target_lds).to_numpy()
                                if exclusion == 'pair_crosschromosome':
                                    mask &= table.chrom.iloc[candidates].ne(table.chrom.iloc[i]).to_numpy()
                                candidates = candidates[mask]
                                controls[i] = candidates
                                groups = set(table.ld.iloc[candidates])
                                counts[i] = len(groups)
                                control_union.update(groups)
                                target_rows.append(dict(**prefix, target=table.unit_id.iloc[i],
                                    dnase_eligible=bool(valid[i]), controls=len(candidates), control_ld=len(groups)))
                            record = dict(**prefix, target_cres=len(targets), target_ld=len(target_lds),
                                target_dnase_eligible=int(valid[targets].sum()), endpoint_snvs=len(endpoint),
                                endpoint_mass=mass, control_ld_union=len(control_union))
                            for minimum in (1, 5, 10):
                                usable = [i for i in targets if counts[i] >= minimum]
                                union = set().union(*(sets[table.unit_id.iloc[i]] for i in usable)) if usable else set()
                                covered = float(data.loc[list(union), method+'_eligible_pip'].sum())
                                record[f'target_fraction_{minimum}ld'] = len(usable)/len(targets) if len(targets) else np.nan
                                record[f'mass_fraction_{minimum}ld'] = covered/mass if mass>0 else np.nan
                            pairs, used_targets, used_controls = [], set(), set()
                            for i in sorted(targets, key=lambda j: (len(controls[j]), table.unit_id.iloc[j])):
                                if table.ld.iloc[i] in used_targets:
                                    continue
                                candidates = np.array([j for j in controls[i] if table.ld.iloc[j] not in used_controls], int)
                                if not len(candidates):
                                    continue
                                distance = np.sum(((features[candidates]-features[i])/limits)**2, axis=1)
                                j = candidates[np.argmin(distance)]
                                used_targets.add(table.ld.iloc[i])
                                used_controls.add(table.ld.iloc[j])
                                pairs.append((i, j))
                                pair_rows.append(dict(**prefix, target=table.unit_id.iloc[i], control=table.unit_id.iloc[j],
                                    target_ld=table.ld.iloc[i], control_ld=table.ld.iloc[j],
                                    target_chrom=table.chrom.iloc[i], control_chrom=table.chrom.iloc[j]))
                            record.update(allocated_pairs=len(pairs), allocated_mass_fraction=np.nan,
                                structural_max_smd=np.nan, diagnostic_max_smd=np.nan,
                                heldout_rep2_smd=np.nan, all_allocated_dnase_eligible=False)
                            if pairs:
                                a, b = np.array(pairs).T
                                structural = smd(base_features[a], base_features[b], base_features)
                                record['structural_max_smd'] = float(structural.max())
                                record['all_allocated_dnase_eligible'] = bool(valid[a].all() and valid[b].all())
                                if record['all_allocated_dnase_eligible']:
                                    balance = smd(diagnostic_features[a], diagnostic_features[b], diagnostic_features[valid])
                                    record['diagnostic_max_smd'] = float(balance.max())
                                    record['heldout_rep2_smd'] = float(balance[len(names)+1])
                                    for name, value in zip(diagnostic_names, balance):
                                        record['smd_'+name] = float(value)
                                allocated = set().union(*(sets[table.unit_id.iloc[i]] for i in a))
                                record['allocated_mass_fraction'] = float(data.loc[list(allocated), method+'_eligible_pip'].sum())/mass if mass>0 else np.nan
                            contribution = data.loc[list(endpoint)].groupby('locus_unit_r2_'+threshold)[method+'_eligible_pip'].sum()
                            record['dominant_ld_mass_share'] = float(contribution.max()/mass) if mass>0 else np.nan
                            record['previous_screen_pass'] = bool(len(target_lds)>=3 and record['target_fraction_5ld']>=.8
                                and record['mass_fraction_5ld']>=.8 and record['structural_max_smd']<=.2)
                            record['diagnostic_screen_pass'] = bool(record['previous_screen_pass'] and record['diagnostic_max_smd']<=.2)
                            summaries.append(record)
                    print('MATCH_DONE', method, threshold, setting, mode, flush=True)
    result = pd.DataFrame(summaries)
    assert len(result) == 13536
    save(result, out / 'cre_matching_feasibility.tsv.gz')
    save(pd.DataFrame(target_rows), out / 'cre_target_control_counts.tsv.gz')
    pairs = pd.DataFrame(pair_rows)
    save(pairs, out / 'cre_allocated_pairs.tsv.gz')
    grouping = ['method', 'ld_threshold', 'matching', 'signal_matching', 'control_exclusion']
    summary = result.groupby(grouping).agg(modules=('program', 'size'),
        measured=('target_cres', lambda x: int(x.gt(0).sum())),
        count_coverage80=('target_fraction_5ld', lambda x: int(x.ge(.8).sum())),
        mass_coverage80=('mass_fraction_5ld', lambda x: int(x.ge(.8).sum())),
        previous_screen_pass=('previous_screen_pass', 'sum'),
        diagnostic_screen_pass=('diagnostic_screen_pass', 'sum')).reset_index()
    save(summary, out / 'cre_matching_summary.tsv')
    save(pd.DataFrame(support_rows), out / 'signal_support.tsv')
    save(result.loc[result.diagnostic_screen_pass], out / 'cre_diagnostic_pass.tsv')
    save(result.loc[result.program.isin(PILOT)], out / 'cre_pilot_programs.tsv')
    save(pairs.groupby(grouping+['control']).agg(modules=('program_id', 'nunique')).reset_index(),
         out / 'cre_control_reuse.tsv.gz')
    assert all(sha(path)==digest for path, digest in inputs.items())
    write_json(out / 'summary.json', dict(inputs=inputs, script_sha256=sha(__file__),
        old_inputs_unchanged=True, rows=len(result), modules=len(modules),
        full_inventory_cres=len(signal), signal_eligible_cres=int(signal.dnase_eligible.sum()),
        interpretation='Observable common-support and balance diagnostics only; no P/FDR, no proof of exchangeability.',
        denominator='All prior method-measured CREs retained, including missing quantitative DNase.',
        cross_chromosome='Per target-control pair, additionally excluding all module target LD groups.'))
    write_json(out / 'COMPLETE.json', dict(outputs={p.name: sha(p) for p in out.iterdir() if p.is_file()}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--resources', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    main(args.resources, args.out)
    from audit_mch_dnase_cre_matching import audit
    audit(args.out, args.out.parent / 'audit')
