#!/usr/bin/env python3
"""Independent membership, source-QC, caliper and allocation checks."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from assess_mch_cre_ld_feasibility import BASE, NETWORK, read, sha, write_json


def main(root, out):
    out.mkdir(parents=True, exist_ok=False)
    receipt = json.loads((root/'COMPLETE.json').read_text())
    for name, expected in receipt['outputs'].items():
        assert sha(root/name) == expected
    source = BASE/'foodie_genomewide_background_20261021'
    a = read(source/'annotations/MCH/annotated_gwas.tsv.gz').set_index('variant_key')
    parts = []
    for chrom in range(1, 23):
        v = read(source/'prepared'/f'chr{chrom}'/'variants.tsv.gz').set_index('variant_key')
        ld = read(source/'ld'/f'chr{chrom}'/'variant_units.tsv.gz').set_index('variant_key')
        parts.append(v.join(ld[['unit_r2_0.1', 'unit_r2_0.2']]))
    v = pd.concat(parts)
    summary = read(root/'motif_expansion_feasibility.tsv', dtype={'ld_threshold': str})
    selected = read(root/'motif_selected_controls.tsv.gz', dtype={'ld_threshold': str})
    matches = read(root/'motif_all_matches.tsv.gz', dtype={'ld_threshold': str})
    keys = ['program', 'method', 'target', 'ld_threshold', 'pool', 'domain', 'exclusion']
    assert len(summary) == 96 and not summary.duplicated(keys).any()
    programs = read(NETWORK/'programs.tsv').set_index('human_tf_symbols')
    scores = {program: read(root/f'p{programs.loc[program, "program_index"]:04d}_scores.tsv.gz').set_index('variant_key')
              for program in summary.program.unique()}
    def substitution(row):
        pair = row.ref+row.alt
        return min(pair, pair.translate(str.maketrans('ACGT', 'TGCA')))
    grouped_matches = {key: g for key, g in matches.groupby(keys)}
    grouped_selected = {key: g for key, g in selected.groupby(keys)}
    check_rows = []
    for row in summary.itertuples():
        key = tuple(getattr(row, name) for name in keys)
        m = grouped_matches.get(key, matches.iloc[:0])
        s = grouped_selected.get(key, selected.iloc[:0])
        assert len(m) == row.controls and m.control_ld.nunique() == row.control_ld
        assert m.control_chrom.nunique() == row.control_chromosomes
        assert len(s) == row.selected_ld_groups
        assert s.control_ld.nunique() == len(s) and len(s) <= 20
        assert set(s.control) <= set(m.control)
        if len(s):
            np.testing.assert_allclose(s.weight, 1/len(s))
            np.testing.assert_allclose(s.weight.sum(), 1)
        pip_col, state_col = (('finemap_pip', 'finemap_pip_status') if row.method == 'FINEMAP'
                              else ('gctb_PIP', 'gctb_pip_status'))
        assert a.loc[row.target, state_col] == 'observed_qc_passed'
        assert a.loc[row.target, pip_col] >= .1 and row.target_eligible
        sc = scores[row.program]
        target_ld = v.loc[row.target, 'unit_r2_'+row.ld_threshold]
        for control in m.itertuples():
            k = control.control
            assert a.loc[k, state_col] == 'observed_qc_passed'
            np.testing.assert_allclose(a.loc[k, pip_col], control.control_pip, atol=1e-12)
            if row.pool == 'qc_low_pip_le001': assert a.loc[k, pip_col] <= .01
            assert v.loc[k, 'unit_r2_'+row.ld_threshold] == control.control_ld != target_ld
            if row.exclusion == 'cross_chromosome': assert v.loc[k, 'chrom'] != v.loc[row.target, 'chrom']
            assert sc.loc[k, 'joint_DNase']
            if row.domain == 'FOODIE': assert sc.loc[k, 'joint_FOODIE']
            assert sc.loc[k, 'selected_motif_id'] == sc.loc[row.target, 'selected_motif_id']
            assert substitution(v.loc[k]) == substitution(v.loc[row.target])
            assert abs(a.loc[k, 'maf']-a.loc[row.target, 'maf']) <= .02+1e-12
            assert abs(v.loc[k, 'gc_fraction']-v.loc[row.target, 'gc_fraction']) <= 2/51+1e-12
            assert abs(sc.loc[k, 'binding_fraction']-sc.loc[row.target, 'binding_fraction']) <= .1+1e-12
        check_rows.append(dict(**dict(zip(keys, key)), controls_checked=len(m), selected_checked=len(s), passed=True))
    pd.DataFrame(check_rows).to_csv(out/'membership_checks.tsv', sep='\t', index=False)
    target = summary[['program', 'method', 'target', 'source_target_pip', 'source_target_status']].drop_duplicates()
    target['rsid'] = target.target.map(a.rsid)
    target['modulation'] = [scores[p].loc[k, 'modulation'] for p, k in zip(target.program, target.target)]
    target['binding_fraction'] = [scores[p].loc[k, 'binding_fraction'] for p, k in zip(target.program, target.target)]
    target['nonzero_modulation'] = target.modulation.abs().gt(1e-12)
    target['positive_pwm_binding'] = target.binding_fraction.gt(0)
    target.to_csv(out/'target_identity.tsv', sep='\t', index=False)
    interpreted = summary.merge(target[['program', 'method', 'target', 'rsid', 'modulation',
        'binding_fraction', 'nonzero_modulation', 'positive_pwm_binding']],
        on=['program', 'method', 'target'], validate='many_to_one')
    interpreted['background_and_nonzero_score_screen'] = (interpreted.screen_pass &
        interpreted.nonzero_modulation & interpreted.positive_pwm_binding)
    interpreted['interpretation'] = np.where(interpreted.nonzero_modulation,
        np.where(interpreted.screen_pass, 'background_feasible_nonzero_score_not_significance',
                 'insufficient_background_nonzero_score'),
        np.where(interpreted.screen_pass, 'background_feasible_zero_score_diagnostic_only',
                 'insufficient_background_zero_score'))
    interpreted.to_csv(out/'motif_readiness_interpretation.tsv', sep='\t', index=False)
    # Both LD thresholds must pass under the same prespecified setting.
    cols = [c for c in keys if c != 'ld_threshold']
    stable = summary.groupby(cols).agg(ld_settings=('ld_threshold', 'nunique'),
        both_pass=('screen_pass', 'all'), min_control_ld=('control_ld', 'min'),
        max_smd=('max_abs_smd', 'max')).reset_index()
    stable.to_csv(out/'stability_across_ld.tsv', sep='\t', index=False)
    write_json(out/'audit.json', dict(source_hashes_verified=True, all_membership_checks_passed=True,
        rows_checked=len(summary), match_rows_checked=len(matches), selected_rows_checked=len(selected),
        source_inputs_unchanged=json.loads((root/'summary.json').read_text())['old_inputs_unchanged'],
        missing_pip_used_as_zero=False, method_pips_pooled=False,
        background_screen_with_nonzero_target_score=int(interpreted.background_and_nonzero_score_screen.sum()),
        caution='Passing feasibility is not calibrated significance; accessible and footprint backgrounds have different nulls.'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    main(args.root, args.out)
