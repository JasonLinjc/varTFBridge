#!/usr/bin/env python3
"""Separate GWFM, FINEMAP and intersection backgrounds; never replace PIPs."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_nfat_capped_matching import fit_capped
from run_nfat_continuous_matching import select, freeze_json
from integrate_nfat_chain_calibration import BASE, KEY, digest, read

PREVIOUS = BASE / 'foodie_nfat_continuous_matching_20261021/results'
ANNOTATION = BASE / 'foodie_genomewide_background_20261021/annotations/RBCDW'
GWFM = Path('/__vartfbridge__/work/erythroid14_regenie_gwfm_hg38_20260915/traits/RBCDW')
SUPPLEMENT = BASE / 'foodie_nfat_control_finemap_20261021'


def assert_same_pips(left, right):
    """Permit CSV float roundtrip only, never missingness/threshold changes."""
    np.testing.assert_allclose(left, right, equal_nan=True, rtol=1e-12, atol=0)
    assert left.isna().equals(right.isna())
    for threshold in [0, .01, .1, 1]:
        assert left.lt(threshold).equals(right.lt(threshold))
        assert left.eq(threshold).equals(right.eq(threshold))


def method_masks(frame):
    g = (frame.gctb_pip_status.eq('observed_qc_passed')
         & frame.gctb_PIP.between(0, .01, inclusive='left'))
    f = (frame.finemap_pip_status.eq('observed_qc_passed')
         & frame.finemap_pip.between(0, .01, inclusive='left'))
    extra = frame['supplement_robust_low'] if 'supplement_robust_low' in frame else False
    f = f | extra
    return {'GWFM': g, 'FINEMAP': f, 'BOTH': g & f}


def stable(value):
    return hashlib.sha256(('nfat-three-backgrounds-v1:' + value).encode()).hexdigest()


def cohort(frame, target):
    # Identical outcome/PIP-blind developmental pseudo-targets for all backgrounds.
    d = select(frame.loc[~frame.wide], target).copy()
    d['order'] = d.control_variant_key.map(stable)
    d = d.sort_values('order').drop_duplicates('unit_id')
    return d.groupby('chrom', sort=True).head(5).drop(columns='order')


def measure(d):
    return dict(n=len(d), ld_groups=int(d.unit_id.nunique()), chromosomes=int(d.chrom.nunique()))


def matching_pool(frame, mask):
    d = frame.loc[mask].copy()
    d['known_low'] = True
    d['unknown'] = False
    return d


def main(args):
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    inputs = {}

    def remember(path):
        inputs[str(path)] = digest(path)
        return path

    source_path = remember(PREVIOUS / 'expanded_accessible_source.tsv.gz')
    prior = json.loads(remember(PREVIOUS / 'COMPLETE.json').read_text())
    assert inputs[str(source_path)] == prior['outputs_sha256'][source_path.name]
    source = read(source_path)
    assert source.control_variant_key.is_unique and len(source) == 30248
    annpath = remember(ANNOTATION / 'annotated_gwas.tsv.gz')
    annreceipt = json.loads(remember(ANNOTATION / 'COMPLETE.json').read_text())
    assert inputs[str(annpath)] == annreceipt['outputs'][annpath.name]
    a = read(annpath).set_index('variant_key').loc[source.control_variant_key].reset_index()
    source = source.reset_index(drop=True)
    for name in ['gctb_PIP', 'finemap_pip']:
        assert_same_pips(source[name], a[name])
    for name in ['gctb_pip_status', 'finemap_pip_status']:
        assert source[name].equals(a[name])
    extra = ['gctb_GelmanRubin_R', 'gctb_af_difference', 'gctb_skeptical',
             'gctb_Name', 'gctb_A1', 'gctb_A2', 'ref', 'alt']
    for name in extra:
        source[name] = a[name]
    pair_ok = ((a.gctb_A1.eq(a.ref) & a.gctb_A2.eq(a.alt))
               | (a.gctb_A1.eq(a.alt) & a.gctb_A2.eq(a.ref)))
    raw_qc = (a.gctb_Name.notna() & a.gctb_PIP.between(0, 1)
              & np.isfinite(a.gctb_GelmanRubin_R) & a.gctb_GelmanRubin_R.le(1.2)
              & ~a.gctb_skeptical & a.gctb_af_difference.le(.1) & pair_ok)
    # A failed/ambiguous saved state is never promoted solely by this check.
    passed = source.gctb_pip_status.eq('observed_qc_passed')
    assert raw_qc.loc[passed].all()
    source['gwfm_alleles_verified'] = pair_ok
    par = pd.read_csv(remember(GWFM / 'results/RBCDW_hg38.parRes'), sep=r'\s+')
    annpar = pd.read_csv(remember(GWFM / 'results/RBCDW_hg38.parSetRes'), sep=r'\s+')
    remember(GWFM / 'qc/postfit.json')
    global_pass = bool(np.isfinite(par.GelmanRubin_R).all() & par.GelmanRubin_R.le(1.2).all())
    annotation_flags = ~np.isfinite(annpar.GelmanRubin_R) | annpar.GelmanRubin_R.gt(1.2)
    annpar.loc[annotation_flags].to_csv(out / 'gwfm_annotation_parameter_flags.tsv', sep='\t', index=False)
    source['supplement_robust_low'] = False
    source['supplement_primary_pip'] = np.nan
    source['supplement_wide_pip'] = np.nan
    supplement_state = {'used': False, 'status': 'not_in_baseline'}
    if args.include_supplement:
        summary_path = SUPPLEMENT / 'collected/summary.json'
        table_path = SUPPLEMENT / 'collected/control_assessment.tsv'
        if summary_path.exists() and table_path.exists():
            info = json.loads(remember(summary_path).read_text())
            supp = read(remember(table_path))
            assert len(supp) == 124 and supp.control_variant_key.is_unique
            assert supp.finemap_pip.isna().all()
            good = supp.loc[supp.new_robust_low_pip.eq(True)]
            assert good.primary_low_pip_pass.all() and good.wide_low_pip_pass.all()
            if len(good):
                assert good.primary_pip_max.lt(.01).all() and good.wide_pip_max.lt(.01).all()
            assert set(good.control_variant_key) <= set(source.control_variant_key)
            chosen = source.control_variant_key.isin(good.control_variant_key)
            assert source.loc[chosen, 'finemap_pip'].isna().all()
            # Same-method supplementary evidence is kept in separately named columns.
            source.loc[chosen, 'supplement_robust_low'] = True
            for mode in ['primary', 'wide']:
                if f'{mode}_pip_max' in supp:
                    source[f'supplement_{mode}_pip'] = source.control_variant_key.map(
                        supp.set_index('control_variant_key')[f'{mode}_pip_max'])
            supplement_state = dict(used=True, qualified=len(good),
                completed_regions=info['complete_regions'], planned_regions=info['planned_regions'],
                status='complete' if info['complete_regions'] == info['planned_regions'] else 'partial')
        else:
            supplement_state = dict(used=False, status='collection_unavailable_no_substitution')
    target = source.loc[source.control_variant_key.eq(KEY)].iloc[0].to_dict()
    masks = method_masks(source)
    for method, mask in masks.items():
        source[method + '_low'] = mask
    source['cross_method_high_conflict'] = ((masks['GWFM'] & source.finemap_pip.ge(.1))
                                          | (masks['FINEMAP'] & source.gctb_PIP.ge(.1)))
    for method in ['gctb', 'finemap']:
        pip = 'gctb_PIP' if method == 'gctb' else 'finemap_pip'
        unknown = source[method + '_pip_status'].eq('not_assessed_or_unmatched')
        assert source.loc[unknown, pip].isna().all()
    qc = dict(global_parameters=len(par), global_rhat_max=float(par.GelmanRubin_R.max()),
        global_screen_pass=global_pass, annotation_parameters=len(annpar),
        annotation_rhat_flags=int(annotation_flags.sum()),
        annotation_rhat_max=float(annpar.GelmanRubin_R.max()),
        original_gwfm_ld='UKB10K-based', matching_ld='hg38 UKB25K EUR 24986',
        gctb_status_counts=source.gctb_pip_status.value_counts().to_dict(),
        finemap_status_counts=source.finemap_pip_status.value_counts().to_dict(),
        own_gwfm_pass_verified=int(passed.sum()),
        interpretation='Variant-screened background only; annotation convergence warnings prevent full model certification')
    freeze_json(out / 'qc_summary.json', qc)
    source.to_csv(out / 'source_with_separate_method_flags.tsv.gz', sep='\t', index=False)
    pseudos = cohort(source, target)
    pseudos[['control_variant_key', 'chrom', 'unit_id']].to_csv(out / 'pseudo_target_cohort.tsv', sep='\t', index=False)
    attrition, rows, memberships, validation, deletion, overlap = [], [], [], [], [], []
    target_sets = {}
    conditions = [
        ('exclude_chr21', lambda d: d.chrom.ne('chr21')),
        ('exclude_wide_LD', lambda d: ~d.wide),
        ('adjacent_bins', lambda d: d.maf_bin.sub(target['maf_bin']).abs().le(1)
         & d.gc_bin.sub(target['gc_bin']).abs().le(1)),
        ('MAF_caliper', lambda d: d.maf.sub(target['maf']).abs().le(.05 + 1e-12)),
        ('GC_caliper', lambda d: d.gc_fraction.sub(target['gc_fraction']).abs().le(.1 + 1e-12)),
        ('binding_caliper', lambda d: d.binding.sub(target['binding']).abs().le(.1 + 1e-12)),
    ]
    for method, mask in masks.items():
        pool = matching_pool(source, mask)
        d = pool.copy()
        attrition.append(dict(method=method, stage='own_method_low_and_QC', **measure(d)))
        for stage, condition in conditions:
            d = d.loc[condition(d)].copy()
            attrition.append(dict(method=method, stage=stage, **measure(d)))
        pool = pool.loc[~pool.wide & pool.chrom.ne('chr21')].copy()
        controls = select(pool, target)
        assert set(d.control_variant_key) == set(controls.control_variant_key)
        target_sets[method] = set(controls.control_variant_key)
        profiles = [('independent', controls),
                    ('legacy_cross_method_high_veto', controls.loc[~controls.known_raw_high_pip])]
        if method != 'FINEMAP':
            profiles.append(('strict_variant_rhat_1_05', controls.loc[controls.gctb_GelmanRubin_R.le(1.05)]))
        for profile, members in profiles:
            stats, weighted = fit_capped(members, target)
            rows.append(dict(method=method, profile=profile,
                cross_method_high_conflicts=int(members.cross_method_high_conflict.sum()), **stats))
            memberships.append(weighted.assign(method=method, profile=profile))
        for field, label in [('chrom', 'LOCO'), ('unit_id', 'LOGO')]:
            for value in sorted(controls[field].unique()):
                stats, _ = fit_capped(controls.loc[controls[field].ne(value)], target)
                deletion.append(dict(method=method, mode=label, removed=value, **stats))
        for pseudo in pseudos.to_dict('records'):
            members = select(pool, pseudo)
            assert not members.chrom.isin(['chr21', pseudo['chrom']]).any()
            stats, _ = fit_capped(members, pseudo)
            validation.append(dict(method=method, pseudo_key=pseudo['control_variant_key'],
                pseudo_chrom=pseudo['chrom'], evaluation='shared_cohort_development_not_independent_confirmation', **stats))
    assert target_sets['BOTH'] == target_sets['GWFM'] & target_sets['FINEMAP']
    for x in target_sets:
        for y in target_sets:
            a, b = target_sets[x], target_sets[y]
            overlap.append(dict(method_a=x, method_b=y, intersection=len(a & b),
                only_a=len(a - b), union=len(a | b), jaccard=len(a & b) / len(a | b) if a | b else None))
    v = pd.DataFrame(validation)
    validation_summary = []
    for method, d in v.groupby('method'):
        ch = d.groupby('pseudo_chrom').primary_readiness_pass.mean()
        gate = bool(len(d) and d.primary_readiness_pass.mean() >= .8 and len(ch) >= 10 and ch.ge(.5).all())
        validation_summary.append(dict(method=method, assessed=len(d), chromosomes=len(ch),
            passed=int(d.primary_readiness_pass.sum()), pass_fraction=float(d.primary_readiness_pass.mean()),
            validation_gate=gate))
    pd.DataFrame(rows).to_csv(out / 'target_matching_summary.tsv', sep='\t', index=False)
    pd.concat(memberships, ignore_index=True).to_csv(out / 'target_membership.tsv.gz', sep='\t', index=False)
    pd.DataFrame(attrition).to_csv(out / 'attrition.tsv', sep='\t', index=False)
    pd.DataFrame(overlap).to_csv(out / 'overlap.tsv', sep='\t', index=False)
    pd.DataFrame(deletion).to_csv(out / 'deletion_sensitivity.tsv.gz', sep='\t', index=False)
    v.to_csv(out / 'heldout_matching.tsv.gz', sep='\t', index=False)
    pd.DataFrame(validation_summary).to_csv(out / 'validation_summary.tsv', sep='\t', index=False)
    pd.crosstab(source.gctb_pip_status, source.finemap_pip_status).to_csv(out / 'method_QC_status_crosstab.tsv', sep='\t')
    assert all(digest(p) == h for p, h in inputs.items()), 'Inputs changed during analysis'
    freeze_json(out / 'COMPLETE.json', dict(lifecycle='completed_background_comparison',
        target=KEY, source_variants=len(source), inputs_sha256=inputs, target_results=rows,
        validation=validation_summary, supplement=supplement_state, qc=qc,
        fully_validated_background=False, formal_calibration=False, pip_imputed=False,
        methods_statistically_independent=False, existing_results_modified=False,
        outputs_sha256={p.name: digest(p) for p in out.iterdir() if p.is_file()}))
    print(json.dumps(dict(target_results=rows, validation=validation_summary,
                         supplement=supplement_state, qc=qc), indent=2), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--include-supplement', action='store_true')
    main(p.parse_args())
