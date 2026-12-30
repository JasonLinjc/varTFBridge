#!/usr/bin/env python3
"""Preserve inputs, normalize evidence and audit three representative regions on HPC."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time
from collections import Counter, defaultdict

BASE = Path('/__vartfbridge__/work')
PROJECT = BASE / 'varTFBridge'
PROJECTION = PROJECT / 'foodie_erythroid14_projection_20261022'
SCOPE = PROJECT / 'k562_noncoding_scope_audit_20261102/attempt2'
BINARY = BASE / 'software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64'
TARGETS = [
    ('rs4332427', 'RBCDW', 'RBCDWclump_chr10_23909717_25769714'),
    ('rs10133795', 'MRV', 'MRVclump_chr14_22762071_23853870'),
    ('rs144204502', 'MCV', 'MCVclump_chr17_77356380_78782255'),
]


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def rows(path, whitespace=False):
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rt') as handle:
        if whitespace:
            header = next(handle).split()
            for line in handle:
                fields = line.split()
                if fields:
                    assert len(fields) == len(header), path
                    yield dict(zip(header, fields))
        else:
            yield from csv.DictReader(handle, delimiter='\t')


def write_table(path, records):
    records = list(records)
    assert records
    fields = list(dict.fromkeys(k for row in records for k in row))
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'wt') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(records)


def dump(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n')


def source_locus(trait, locus):
    return BASE / 'erythroid14_regenie_clump_finemap_hg38_20260919/traits' / trait / 'loci' / locus


def log_metrics(path):
    text = path.read_text()
    post = text.split('- Post-Pr(# of causal SNPs is k)')[1]
    masses = dict((int(k), float(p)) for k, p in re.findall(r'^\s+(\d+) -> ([\deE.+-]+)', post, re.M))
    return dict(
        version=re.search(r'Welcome to FINEMAP (v[\d.]+)', text)[1],
        expected_k=float(re.search(r'Post-expected # of causal SNPs\s*:\s*([\d.]+)', text)[1]),
        posterior_k=masses,
        convergence_reported=bool(re.search(r'converged after \d+ iterations', text)),
        iterations=int(re.search(r'converged after (\d+) iterations', text)[1]) if 'converged after' in text else None,
        cap=int(re.search(r'n-causal-snps\s*:\s*(\d+)', text)[1]),
    )


def credible(path, target):
    lines = path.read_text().splitlines()
    posterior = float(lines[0].split('=')[-1])
    header_idx = next(i for i, s in enumerate(lines) if s.startswith('index '))
    header = lines[header_idx].split()
    matrix = [dict(zip(header, line.split())) for line in lines[header_idx + 1:] if line.strip()]
    result = []
    for column in header:
        if not re.fullmatch(r'cred\d+', column):
            continue
        members = [r[column] for r in matrix if r.get(column, 'NA') not in ['NA', 'nan', '0']]
        if target in members:
            result.append(dict(file=path.name, conditional_k=int(path.suffix.replace('.cred', '')),
                               model_posterior=posterior, set=column, size=len(members),
                               members=members))
    return result


def prepare(root):
    (root / 'tables').mkdir(parents=True, exist_ok=True)
    sources = [PROJECTION / 'results/evidence/all_projection_eligibility.tsv.gz',
               PROJECTION / 'results/ai_coverage/candidate_cell_coverage.tsv.gz',
               PROJECTION / 'results/chains/all_candidate_chains.tsv.gz',
               SCOPE / 'all_K562_variant_scope.tsv', SCOPE / 'all_K562_original_genetic_QC.tsv.gz',
               root / 'inputs/trait_method_qc.tsv']
    before = {str(p): sha(p) for p in sources}
    ai = {(r['cell'], r['variant_key']): r for r in rows(sources[1])}
    assert len(ai) == 1763
    scope = {r['variant_key']: r for r in rows(sources[3])}
    assert len(scope) == 462
    trait_qc = {r['trait']: r for r in rows(sources[5])}
    chains = defaultdict(list)
    for r in rows(sources[2]):
        chains[r['cell'], r['variant_key']].append(r)
    # Normalize tables instead of repeating edges across every trait.
    candidate_rows = []
    for key, a in ai.items():
        c = chains[key]
        s = scope.get(key[1], {}) if key[0] == 'K562' else {}
        candidate_rows.append(dict(a, **{'scope_' + k: v for k, v in s.items() if k not in ['rsid', 'variant_key']},
            chain_count=len(c), chain_ids=';'.join(sorted(x['chain_id'] for x in c)),
            chain_source=str(sources[2]), scope_audit_status='audited' if s else 'not_audited_in_K562_scope_review',
            tf_summary=';'.join(sorted(set(x['human_tf_symbols'] for x in c))),
            gene_summary=';'.join(sorted(set(x['target_gene_symbol'] for x in c)))))
    overlay = {(r['cell'], r['variant_key'], r['trait'], r['locus_id']): r for r in rows(sources[4])}
    genetics = []
    used = set()
    for old in rows(sources[0]):
        if (old['cell'], old['variant_key']) not in ai:
            continue
        key = tuple(old[k] for k in ['cell', 'variant_key', 'trait', 'locus_id'])
        assert key not in used
        used.add(key)
        r = overlay.get(key, old).copy()
        q = trait_qc[r['trait']]
        r.update(effect_allele=r['alt'], beta_units='source_GWAS_scale_not_reinterpreted',
                 gctb_global_rhat_flags=q['gctb_global_rhat_flags'],
                 gctb_nonfinite_parameter_sd=q['gctb_nonfinite_parameter_sd'],
                 genetic_source=str(sources[4] if key in overlay else sources[0]),
                 finemap_ld='native_hg38_UKB25K_EUR_n24986', gctb_ld='UKB10K_based_hg38_coordinate_view')
        genetics.append(r)
    write_table(root / 'tables/candidate_cell_master.tsv.gz', candidate_rows)
    write_table(root / 'tables/candidate_trait_evidence.tsv.gz', genetics)
    bounded = {'rs4332427', 'rs10133795', 'rs144204502', 'rs187500777', 'rs57565032', 'rs73900579'}
    write_table(root / 'tables/six_case_candidate_summary.tsv', [r for r in candidate_rows if r['rsid'] in bounded and r['cell'] == 'K562'])
    write_table(root / 'tables/six_case_all_trait_evidence.tsv', [r for r in genetics if r['rsid'] in bounded and r['cell'] == 'K562'])
    # Original logs, exact allele/frequency rows and model-conditional sets.
    audit = []
    for rs, trait, locus in TARGETS:
        p = source_locus(trait, locus)
        names = ['summary.tsv', 'ld.snplist', 'ld.variant_qc.tsv', 'ld_summary_qc.json',
                 'finemap/input.z', 'finemap/output.snp', 'finemap/output.log_sss',
                 'susie/pip.tsv', 'susie/diagnostics.tsv', 'susie/credible_sets.tsv']
        names += [str(f.relative_to(p)) for f in (p / 'finemap').glob('output.cred*')]
        hashes = {n: sha(p / n) for n in names}
        summary = next(r for r in rows(p / 'summary.tsv') if r['rsid'] == rs)
        ld = next(r for r in rows(p / 'ld.variant_qc.tsv') if r['rsid'] == rs)
        fm = next(r for r in rows(p / 'finemap/output.snp', True) if r['rsid'] == rs)
        su = next(r for r in rows(p / 'susie/pip.tsv') if r['rsid'] == rs)
        diag = {r['metric']: r['value'] for r in rows(p / 'susie/diagnostics.tsv')}
        su_cs = list(rows(p / 'susie/credible_sets.tsv'))
        target_sets = {r['credible_set'] for r in su_cs if r['rsid'] == rs}
        genetic = next(r for r in genetics if r['rsid'] == rs and r['trait'] == trait and r['cell'] == 'K562')
        assert summary['allele1'] == genetic['alt'] and summary['allele2'] == genetic['ref']
        assert float(fm['prob']) == float(genetic['finemap_pip'])
        a = dict(rsid=rs, trait=trait, locus_id=locus, source_path=str(p), summary=summary,
                 ld_variant=ld, ld_summary=json.loads((p / 'ld_summary_qc.json').read_text()),
                 af_absolute_difference=abs(float(summary['effect_allele_frequency']) - float(ld['ld_a1_frequency'])),
                 finemap=log_metrics(p / 'finemap/output.log_sss'), finemap_target_pip=float(fm['prob']),
                 susie_target_pip=float(su['pip']), susie_diagnostics=diag,
                 susie_target_sets=[r for r in su_cs if r['credible_set'] in target_sets],
                 finemap_target_sets=[s for f in (p / 'finemap').glob('output.cred*') for s in credible(f, rs)],
                 source_sha256=hashes, ld_stat=dict(size=(p / 'ld.ld').stat().st_size, mtime_ns=(p / 'ld.ld').stat().st_mtime_ns),
                 original_qc=genetic, ld_z_consistency='not_established_by_frequency_check; original_susie_rss_pending')
        audit.append(a)
    dump(root / 'tables/original_three_locus_audit.json', audit)
    summary = dict(candidate_cells=len(ai), unique_variants=len(set(k[1] for k in ai)),
                   genetic_rows=len(genetics), chains=sum(map(len, chains.values())),
                   cells=dict(Counter(k[0] for k in ai)), traits=sorted(set(r['trait'] for r in genetics)),
                   scope_counts=dict(Counter(r['scope_state'] for r in scope.values())),
                   sources_sha256=before, source_unchanged=all(sha(Path(k)) == v for k, v in before.items()),
                   binary_sha256=sha(BINARY), edges_preserved_at=str(sources[2]),
                   scope_component_edges=str(SCOPE / 'all_K562_component_chains_scope_overlay.tsv.gz'),
                   missing_pip_filled=False, methods_pooled=False)
    assert summary['source_unchanged'] and summary['chains'] == 37960
    dump(root / 'tables/master_validation.json', summary)
    print(json.dumps(summary, ensure_ascii=False))


def run(root, index):
    rs, trait, locus = TARGETS[index]
    p = source_locus(trait, locus)
    audit = next(r for r in json.loads((root / 'tables/original_three_locus_audit.json').read_text()) if r['rsid'] == rs)
    assert sha(BINARY) == json.loads((root / 'tables/master_validation.json').read_text())['binary_sha256']
    z = p / 'finemap/input.z'
    for cap in [10, 20]:
        for repeat in [1, 2, 3]:
            d = root / 'runs_v2' / rs / ('k%d_rep%d' % (cap, repeat))
            d.mkdir(parents=True, exist_ok=False)
            assert sha(z) == audit['source_sha256']['finemap/input.z']
            master = dict(z=str(z), ld=str(p / 'ld.ld'), snp=str(d / 'output.snp'),
                          config=str(d / 'output.config'), cred=str(d / 'output.cred'), log=str(d / 'output.log'),
                          n_samples=str(int(audit['ld_summary']['median_n'])))
            with (d / 'master').open('w') as handle:
                w = csv.DictWriter(handle, fieldnames=list(master), delimiter=';', lineterminator='\n'); w.writeheader(); w.writerow(master)
            cmd = [str(BINARY), '--sss', '--in-files', str(d / 'master'), '--n-causal-snps', str(cap),
                   '--n-threads', os.environ.get('SLURM_CPUS_PER_TASK', '8'), '--n-conv-sss', '1000',
                   '--prob-conv-sss-tol', '0.0001', '--n-iter', '1000000', '--n-configs-top', '50000',
                   '--prior-std', '0.05', '--corr-config', '0.95', '--prob-cred-set', '0.95', '--log']
            dump(d / 'command.json', dict(command=cmd, start_ns=time.time_ns(),
                 rng='separate native-RNG processes; no controlled seed CLI; repeats are not proof of independent seeds',
                 original_log_version=audit['finemap']['version'], binary_sha256=sha(BINARY)))
            with (d / 'stdout.txt').open('w') as out, (d / 'stderr.txt').open('w') as err:
                subprocess.run(cmd, stdout=out, stderr=err, check=True, cwd=d)
            snps = list(rows(d / 'output.snp', True))
            ids = [r['rsid'] for r in snps]
            assert len(ids) == len(set(ids)) == audit['ld_summary']['variants']
            assert set(ids) == {r['rsid'] for r in rows(z, True)}
            assert all(math.isfinite(float(r['prob'])) and 0 <= float(r['prob']) <= 1 for r in snps)
            result = log_metrics(d / 'output.log_sss')
            result.update(rsid=rs, trait=trait, repeat=repeat,
                pip=float(next(r['prob'] for r in snps if r['rsid'] == rs)),
                pip_sum=sum(float(r['prob']) for r in snps),
                target_sets=[s for f in d.glob('output.cred*') for s in credible(f, rs)],
                config_sha256=sha(d / 'output.config'))
            dump(d / 'COMPLETE.json', result)
            print(json.dumps(result), flush=True)
    for name, digest in audit['source_sha256'].items():
        assert sha(p / name) == digest
    assert (p / 'ld.ld').stat().st_size == audit['ld_stat']['size']
    assert (p / 'ld.ld').stat().st_mtime_ns == audit['ld_stat']['mtime_ns']
    dump(root / 'runs_v2' / rs / 'PRESERVATION.json', dict(original_small_files_sha256_unchanged=True, ld_size_mtime_unchanged=True))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('mode', choices=['prepare', 'run'])
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--index', type=int)
    args = parser.parse_args()
    if args.mode == 'prepare': prepare(args.root)
    else: run(args.root, args.index)
