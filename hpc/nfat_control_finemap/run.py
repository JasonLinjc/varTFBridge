#!/usr/bin/env python3
"""Frozen 124-control RBCDW FINEMAP supplement; no GCTB substitution."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np
import pandas as pd

BASE = Path('/__vartfbridge__/work/varTFBridge')
OLD = Path('/__vartfbridge__/work/erythroid14_regenie_clump_finemap_hg38_20260919/traits/RBCDW')
MEMBERS = BASE / 'foodie_nfat_continuous_matching_20261021/results/target_weighted_membership.tsv.gz'
ANNOTATED = BASE / 'foodie_genomewide_background_20261021/annotations/RBCDW/annotated_gwas.tsv.gz'
BIN = Path('/__vartfbridge__/work/software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64')
LD = '/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr{}_GEL'
PYTHON = '/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python'


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def save(path, value):
    with Path(path).open('x') as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write('\n')


def key(chrom, pos, a, b):
    return f'{int(chrom)}:{int(pos)}:' + ''.join(sorted([a, b]))


def regions(controls, flank):
    spans = []
    for c, p in sorted(zip(controls.chromosome, controls.position)):
        a, b = max(1, int(p) - flank), int(p) + flank
        if spans and spans[-1][0] == c and a <= spans[-1][2]:
            spans[-1][2] = max(spans[-1][2], b)
        else:
            spans.append([int(c), a, b])
    return spans


def prepare(root):
    if (root / 'manifest.tsv').exists():
        raise FileExistsError('Prepared run exists; never overwrite')
    m = pd.read_csv(MEMBERS, sep='\t')
    m = m.loc[m.comparison.eq('FINEMAP_X')].copy()
    assert len(m) == 124 and m.control_variant_key.is_unique
    assert m.finemap_pip.isna().all() and (~m.inside_selected_region).all()
    assert m.finemap_pip_status.eq('not_assessed_or_unmatched').all()
    assert m.own_pip.isna().all() and m.unknown.all()
    # Preserve matching covariates, not GCTB values, in the frozen target list.
    cols = ['control_variant_key', 'chrom', 'maf', 'gc_fraction', 'binding',
            'unit_id', 'unit_r2_02', 'finemap_pip', 'finemap_pip_status']
    m = m[cols].sort_values('control_variant_key').reset_index(drop=True)
    a = pd.read_csv(ANNOTATED, sep='\t')
    a = a.loc[a.variant_key.isin(m.control_variant_key)]
    assert len(a) == 124 and a.variant_key.is_unique
    a = a[['variant_key', 'rsid', 'chromosome', 'position', 'ref', 'alt']]
    m = m.merge(a, left_on='control_variant_key', right_on='variant_key', validate='one_to_one')
    m.to_csv(root / 'controls.frozen.tsv', sep='\t', index=False, mode='x')
    shutil.copytree(OLD / 'workflow', root / 'workflow', ignore=shutil.ignore_patterns('__pycache__'))
    inputs = {str(p): sha(p) for p in [MEMBERS, ANNOTATED, OLD / 'qc/source.json', BIN]}
    reference_stats = {}
    specs = []
    for label, flank in [('primary', 500000), ('wide', 1000000)]:
        for c, start, end in regions(m, flank):
            ids = m.loc[m.chromosome.eq(c) & m.position.between(start, end), 'control_variant_key']
            specs.append(dict(locus_id=f'{label}_chr{c}_{start}_{end}', mode=label,
                              chrom=c, start=start, end=end, controls=';'.join(ids)))
    manifest = pd.DataFrame(specs)
    for c in sorted(m.chromosome.unique()):
        source = OLD / f'loci/native_hg38_chr{c}_sourceall/summary.raw.tsv'
        inputs[str(source)] = sha(source)
        data = pd.read_csv(source, sep='\t')
        assert data.rsid.is_unique
        prefix = LD.format(c)
        bed = Path(prefix + '.bed')
        reference_stats[str(bed)] = dict(size=bed.stat().st_size, mtime_ns=bed.stat().st_mtime_ns)
        with Path(prefix + '.fam').open() as handle:
            assert sum(1 for _ in handle) == 24986
        bim = pd.read_csv(prefix + '.bim', sep=r'\s+', names=['c', 'rsid', 'cm', 'p', 'a1', 'a2'])
        bim = bim.loc[bim.rsid.isin(data.rsid)].set_index('rsid').loc[data.rsid]
        assert np.array_equal(data.position.to_numpy(), bim.p.to_numpy())
        assert np.array_equal(data.allele1.to_numpy(), bim.a1.to_numpy())
        assert np.array_equal(data.allele2.to_numpy(), bim.a2.to_numpy())
        assert np.allclose(data.z, data.beta / data.se)
        assert np.isfinite(data[['beta', 'se', 'n', 'maf']]).all().all()
        assert data.se.gt(0).all() and data.n.gt(0).all()
        inputs[prefix + '.bim'] = sha(prefix + '.bim')
        inputs[prefix + '.fam'] = sha(prefix + '.fam')
        for idx, r in manifest.loc[manifest.chrom.eq(c)].iterrows():
            part = data.loc[data.position.between(r.start, r.end)].copy()
            sub = m.loc[m.control_variant_key.isin(r.controls.split(';'))]
            for t in sub.itertuples():
                hit = part.loc[part.rsid.eq(t.rsid)]
                assert len(hit) == 1
                s = hit.iloc[0]
                assert key(c, s.position, s.allele1, s.allele2) == key(c, t.position, t.ref, t.alt)
            loc = root / 'loci' / r.locus_id
            loc.mkdir(parents=True, exist_ok=False)
            part.to_csv(loc / 'summary.raw.tsv', sep='\t', index=False)
            part.rsid.to_csv(loc / 'variants.extract', index=False, header=False)
            manifest.loc[idx, 'n_variants_raw'] = len(part)
            manifest.loc[idx, 'status'] = 'ready' if 2 <= len(part) <= 50000 else 'deferred_size'
            manifest.loc[idx, 'source_sha256'] = inputs[str(source)]
            manifest.loc[idx, 'summary_sha256'] = sha(loc / 'summary.raw.tsv')
    manifest.n_variants_raw = manifest.n_variants_raw.astype(int)
    manifest.insert(0, 'task_id', np.arange(len(manifest)))
    manifest.to_csv(root / 'manifest.tsv', sep='\t', index=False, mode='x')
    inputs[str(root / 'controls.frozen.tsv')] = sha(root / 'controls.frozen.tsv')
    save(root / 'inputs.json', inputs)
    save(root / 'reference_stats.json', reference_stats)
    code = list((root / 'code').glob('*')) + list((root / 'workflow').glob('*'))
    with (root / 'code.sha256').open('x') as handle:
        for path in sorted(code):
            if path.is_file():
                handle.write(f'{sha(path)}  {path}\n')
    save(root / 'PREPARED.json', dict(controls=124, regions=len(manifest),
         primary_regions=int((manifest['mode'] == 'primary').sum()),
         wide_regions=int((manifest['mode'] == 'wide').sum()),
         ready=int(manifest.status.eq('ready').sum()), deferred=int(manifest.status.ne('ready').sum()),
         max_variants=int(manifest.n_variants_raw.max()), manifest_sha256=sha(root / 'manifest.tsv'),
         controls_sha256=sha(root / 'controls.frozen.tsv'), gctb_used=False))


def parse_log(text):
    bf = re.search(r'Log10-BF of >= one causal SNP\s*:\s*(\S+)', text)
    post = text.split('Post-Pr(# of causal SNPs is k)')[-1]
    k10 = re.search(r'^\s*10\s*->\s*(\S+)', post, re.M)
    it = re.search(r'converged after\s+(\d+)\s+iterations', text)
    if not bf or not k10:
        raise ValueError('Missing FINEMAP BF or posterior-k diagnostic')
    logbf = float(bf[1])
    p0 = float(np.exp(-np.logaddexp(0, logbf * np.log(10))))
    return dict(converged=it is not None, iterations=int(it[1]) if it else None,
                log10_bf=logbf, posterior_k10=float(k10[1]),
                posterior_null_prior_half=p0)


def assess_fit(frame, summary, log, start, end):
    assert frame.rsid.is_unique and set(frame.rsid) == set(summary.rsid)
    assert np.isfinite(frame.prob).all() and frame.prob.between(0, 1).all()
    q = parse_log(log)
    q['sum_pip'] = float(frame.prob.sum())
    q['saturated'] = bool(q['sum_pip'] >= 9.5 or q['posterior_k10'] > .05)
    pips = summary.rsid.map(frame.set_index('rsid').prob)
    q['boundary_high_pip'] = bool(((summary.position.le(start + 50000)
          | summary.position.ge(end - 50000)) & pips.ge(.1)).any())
    q['pass'] = bool(q['converged'] and not q['saturated'] and not q['boundary_high_pip'])
    return q


def run(root, task):
    subprocess.run(['sha256sum', '--check', str(root / 'code.sha256')], check=True)
    prepared = json.loads((root / 'PREPARED.json').read_text())
    assert sha(root / 'manifest.tsv') == prepared['manifest_sha256']
    row = pd.read_csv(root / 'manifest.tsv', sep='\t').set_index('task_id').loc[task]
    if row.status != 'ready':
        raise ValueError('Oversized or empty region explicitly deferred')
    loc = root / 'loci' / row.locus_id
    assert sha(loc / 'summary.raw.tsv') == row.summary_sha256
    save(loc / 'STARTED.json', dict(task=task, slurm_job=os.environ.get('SLURM_JOB_ID')))
    inputs = json.loads((root / 'inputs.json').read_text())
    bed = Path(LD.format(row.chrom) + '.bed')
    ref_stat = json.loads((root / 'reference_stats.json').read_text())[str(bed)]
    assert bed.stat().st_size == ref_stat['size'] and bed.stat().st_mtime_ns == ref_stat['mtime_ns']
    assert sha(BIN) == inputs[str(BIN)]
    for ext in ['.bim', '.fam']:
        assert sha(LD.format(row.chrom) + ext) == inputs[LD.format(row.chrom) + ext]
    subprocess.run([PYTHON, str(root / 'workflow/ld_for_locus.py'), '--root', str(root),
                    '--locus', row.locus_id, '--chrom', str(row.chrom)], check=True)
    summary = pd.read_csv(loc / 'summary.tsv', sep='\t')
    controls = pd.read_csv(root / 'controls.frozen.tsv', sep='\t')
    controls = controls.loc[controls.control_variant_key.isin(row.controls.split(';'))]
    actual = pd.read_csv(loc / 'ld.variant_qc.tsv', sep='\t').set_index('rsid')
    # Target-to-high-LD-neighbour Z discordance screen; not a full DENTIST test.
    R = np.loadtxt(loc / 'ld.ld')
    assert R.shape == (len(summary), len(summary))
    assert np.isfinite(R).all() and np.allclose(R, R.T, atol=1e-10)
    assert np.allclose(np.diag(R), 1, atol=1e-10)
    z = summary.z.to_numpy()
    diagnostics = []
    for c in controls.itertuples():
        hits = np.flatnonzero(summary.rsid.eq(c.rsid))
        rec = dict(control_variant_key=c.control_variant_key, rsid=c.rsid,
                   in_ld=bool(len(hits)), high_ld_z_discordance=False)
        if len(hits):
            i = hits[0]
            r = R[i]
            keep = r * r >= .9
            keep[i] = False
            residual = np.abs(z[i] - r[keep] * z[keep]) / np.sqrt(np.maximum(1 - r[keep] ** 2, 1e-6))
            rec['max_high_ld_standardized_z_residual'] = float(residual.max()) if len(residual) else None
            rec['high_ld_neighbours'] = int(keep.sum())
            rec['high_ld_z_discordance'] = bool((residual > 8).any())
            f = float(actual.loc[c.rsid, 'ld_a1_frequency'])
            miss = float(actual.loc[c.rsid, 'missing_rate'])
            rec['ld_minor_allele_count_actual'] = min(f, 1 - f) * 2 * 24986 * (1 - miss)
            rec['frequency_difference'] = abs(float(summary.iloc[i].effect_allele_frequency) - f)
            rec['variant_qc_pass'] = bool(rec['ld_minor_allele_count_actual'] >= 20
                 and rec['frequency_difference'] <= .1 and not rec['high_ld_z_discordance'])
        else:
            rec['variant_qc_pass'] = False
        diagnostics.append(rec)
    del R
    pd.DataFrame(diagnostics).to_csv(loc / 'target_input_qc.tsv', sep='\t', index=False)
    repetitions = 2 if row['mode'] == 'primary' else 1
    all_fits, qc = [], []
    for rep in range(repetitions):
        directory = loc / f'fit{rep + 1}'
        directory.mkdir()
        template = pd.read_csv(loc / 'finemap/master', sep=';')
        for column, suffix in [('snp', 'snp'), ('config', 'config'), ('cred', 'cred'), ('log', 'log')]:
            template[column] = str(directory / ('output.' + suffix))
        template.to_csv(directory / 'master', sep=';', index=False)
        command = [str(BIN), '--sss', '--in-files', str(directory / 'master'),
                   '--n-causal-snps', '10', '--n-threads', os.environ.get('SLURM_CPUS_PER_TASK', '8'),
                   '--n-conv-sss', '1000', '--n-iter', '100000', '--prior-std', '0.05',
                   '--prob-conv-sss-tol', '0.001', '--prob-cred-set', '0.95', '--log']
        save(directory / 'command.json', command)
        with (directory / 'stdout.log').open('x') as handle:
            subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=True)
        f = pd.read_csv(directory / 'output.snp', sep=r'\s+')
        log = (directory / 'output.log_sss').read_text()
        report = assess_fit(f, summary, log, row.start, row.end)
        report['output_sha256'] = sha(directory / 'output.snp')
        save(directory / 'QC.json', report)
        all_fits.append(f.set_index('rsid').prob)
        qc.append(report)
    rep_delta = float((all_fits[0] - all_fits[-1]).abs().max())
    stable = rep_delta <= .05
    out = pd.DataFrame(diagnostics)
    for rep, f in enumerate(all_fits, 1):
        out[f'pip_rep{rep}'] = out.rsid.map(f)
    out['pip_max'] = out[[f'pip_rep{r + 1}' for r in range(repetitions)]].max(axis=1, skipna=False)
    out['pip_min'] = out[[f'pip_rep{r + 1}' for r in range(repetitions)]].min(axis=1, skipna=False)
    out['target_replicate_stable'] = out.pip_max.sub(out.pip_min).le(.002)
    n_ratio = float(summary.n.max() / summary.n.min())
    out['region_qc_pass'] = all(q['pass'] for q in qc) and stable and n_ratio <= 1.05
    out['low_pip_pass'] = out.region_qc_pass & out.variant_qc_pass & out.target_replicate_stable & out.pip_max.lt(.01)
    out['locus_id'] = row.locus_id
    out['mode'] = row['mode']
    out.to_csv(loc / 'control_results.tsv', sep='\t', index=False)
    save(loc / 'COMPLETE.json', dict(fits=qc, all_snp_max_replicate_pip_difference=rep_delta,
         regional_n_ratio=n_ratio, controls=len(out), low_pip_pass=int(out.low_pip_pass.sum()),
         results_sha256=sha(loc / 'control_results.tsv'),
         interpretation='Conditional PIPs; null posterior is a prior-sensitive diagnostic, not imputation'))


def collect(root):
    outdir = root / 'collected'
    outdir.mkdir(exist_ok=False)
    manifest = pd.read_csv(root / 'manifest.tsv', sep='\t')
    frozen = pd.read_csv(root / 'controls.frozen.tsv', sep='\t')
    parts, states = [], []
    for r in manifest.itertuples():
        loc = root / 'loci' / r.locus_id
        complete = (loc / 'COMPLETE.json').exists()
        states.append(dict(locus_id=r.locus_id, mode=r.mode, completed=complete, planned_status=r.status))
        if complete:
            receipt = json.loads((loc / 'COMPLETE.json').read_text())
            assert sha(loc / 'control_results.tsv') == receipt['results_sha256']
            parts.append(pd.read_csv(loc / 'control_results.tsv', sep='\t'))
    result = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    combined = frozen.copy()
    for mode in ['primary', 'wide']:
        if len(result):
            sub = result.loc[result['mode'].eq(mode)].drop(columns=['rsid', 'mode'])
            assert sub.control_variant_key.is_unique
            sub = sub.rename(columns={c: f'{mode}_{c}' for c in sub if c != 'control_variant_key'})
            combined = combined.merge(sub, on='control_variant_key', how='left', validate='one_to_one')
        column = f'{mode}_low_pip_pass'
        if column not in combined:
            combined[column] = False
    combined['new_robust_low_pip'] = (combined.primary_low_pip_pass.eq(True)
                                     & combined.wide_low_pip_pass.eq(True))
    combined['supplement_status'] = np.where(combined.new_robust_low_pip,
          'robust_low_conditional_pip_under_prespecified_QC', 'not_qualified_or_incomplete')
    # Original missing FINEMAP field remains missing; never overwrite old state.
    assert combined.finemap_pip.isna().all()
    combined.to_csv(outdir / 'control_assessment.tsv', sep='\t', index=False)
    pd.DataFrame(states).to_csv(outdir / 'region_status.tsv', sep='\t', index=False)
    save(outdir / 'summary.json', dict(frozen_controls=124,
         complete_regions=sum(s['completed'] for s in states), planned_regions=len(states),
         primary_low_candidates=int(combined.primary_low_pip_pass.eq(True).sum()),
         new_robust_low_pip=int(combined.new_robust_low_pip.sum()),
         original_low_controls=59, potential_low_total=59 + int(combined.new_robust_low_pip.sum()),
         old_59_have_less_stringent_QC=True, matching_refit_required=True,
         unknown_pip_imputed=False, gctb_used=False,
         caveat='Low RBCDW conditional PIP is not evidence of no regulatory function; matching and LD-aware calibration remain separate.'))


def dispatch(root):
    assert (root / 'PREPARED.json').exists()
    manifest = pd.read_csv(root / 'manifest.tsv', sep='\t')
    jobs = []
    # Resource classes retain all eligible variants; no thinning.
    for label, mask, memory, throttle in [
        ('standard', manifest.n_variants_raw.le(15000), '96G', 8),
        ('large', manifest.n_variants_raw.gt(15000), '192G', 2),
    ]:
        ids = manifest.loc[mask & manifest.status.eq('ready'), 'task_id'].tolist()
        if not ids:
            continue
        cmd = ['sbatch', '--parsable', '-p', 'cpu2', '-c', '8', '--mem', memory,
               '-t', '2-00:00:00', '-J', 'nfat124_' + label,
               '--array', ','.join(map(str, ids)) + f'%{throttle}',
               '-o', str(root / 'logs/%A_%a.out'), '-e', str(root / 'logs/%A_%a.err'),
               str(root / 'code/run.sh'), str(root), 'run']
        job = subprocess.check_output(cmd, text=True).strip().split(';')[0]
        jobs.append(dict(job_id=job, resource_class=label, tasks=len(ids), command=cmd))
        save(root / f'submission_{label}.json', jobs[-1])
    cmd = ['sbatch', '--parsable', '-p', 'cpu2', '-c', '1', '--mem', '8G', '-t', '00:30:00',
           '-J', 'nfat124_collect', '--dependency=afterany:' + ':'.join(j['job_id'] for j in jobs),
           '-o', str(root / 'logs/collect_%j.out'), '-e', str(root / 'logs/collect_%j.err'),
           str(root / 'code/run.sh'), str(root), 'collect']
    collect_job = subprocess.check_output(cmd, text=True).strip().split(';')[0]
    save(root / 'submission.json', dict(arrays=jobs, collection_job=collect_job, collection_command=cmd))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage', choices=['prepare', 'run', 'collect', 'dispatch'])
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--task', type=int)
    args = p.parse_args()
    if args.stage == 'run':
        run(args.root, args.task)
    else:
        globals()[args.stage](args.root)
