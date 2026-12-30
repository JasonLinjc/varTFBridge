#!/usr/bin/env python3
"""Audit source frequencies, then run frozen MAC sensitivity branches on HPC."""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import subprocess
import time

import numpy as np
import pandas as pd

BASE = Path('/__vartfbridge__/work')
SOURCE = BASE / 'erythroid14_regenie_clump_finemap_hg38_20260919/traits/MCV/loci/MCVclump_chr17_77356380_78782255'
RAW = BASE / 'erythroid14_regenie_gwfm_hg38_20260915/source/MCV.site_all_site_all_var_result.2025-08-06.txt'
RAW_SHA = 'd43093c2cc37dd192a18595395e1d82f4de530295cdf4099eb7aaf3a954c0455'
LD_SHA = 'c054dd38a0fee3a534853728867ccfdb20713378de28d2de27eb3696a0a03ff8'
REF = Path('/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr17_GEL')
BINARY = BASE / 'software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64'
BINARY_SHA = '41e0af31c18e2e92d2a5fd1fbf35c9832d62ae737746ecd0aa4629a5925c9bcc'
TARGET = 'rs144204502'
DIAG = BASE / 'varTFBridge/rs144204502_ld_diagnostic_20261102'


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def stamp(path):
    s = path.stat()
    return dict(size=s.st_size, mtime_ns=s.st_mtime_ns)


def keys(frame, pos, a, b):
    return [(int(p), *sorted([str(x).upper(), str(y).upper()]))
            for p, x, y in zip(frame[pos], frame[a], frame[b])]


def audit(root):
    out = root / 'audit'
    out.mkdir(exist_ok=False)
    s = pd.read_csv(SOURCE / 'summary.tsv', sep='\t').set_index('rsid', drop=False)
    assert len(s) == 10265 and s.index.is_unique
    previous = json.loads((DIAG / 'results/diagnostic_summary.json').read_text())
    hashes = previous['source_hashes']
    assert all(sha(Path(p)) == h for p, h in hashes.items())
    source_stamps = {str(p): stamp(p) for p in [RAW, SOURCE / 'ld.ld', Path(str(REF)+'.bed')]}
    source_keys = keys(s, 'position', 'allele1', 'allele2')
    assert len(set(source_keys)) == len(s)
    key_to_id = dict(zip(source_keys, s.index))
    matched = []
    cols = ['CHROM', 'GENPOS', 'ID', 'ALLELE0', 'ALLELE1', 'A1FREQ', 'INFO',
            'N', 'TEST', 'BETA', 'SE', 'MAC']
    for chunk in pd.read_csv(RAW, sep='\t', usecols=cols, dtype=str, chunksize=250000):
        part = chunk.loc[chunk.CHROM.eq('17') & pd.to_numeric(chunk.GENPOS).between(77356380, 78782255)].copy()
        if part.empty:
            continue
        part['rsid'] = [key_to_id.get(k, '') for k in keys(part, 'GENPOS', 'ALLELE0', 'ALLELE1')]
        matched.append(part.loc[part.rsid.ne('')])
    raw = pd.concat(matched).set_index('rsid', drop=False)
    assert raw.index.is_unique and set(raw.index) == set(s.index)
    raw = raw.loc[s.index]
    assert raw.TEST.eq('ADD').all()
    same = raw.ALLELE1.str.upper().to_numpy() == s.allele1.to_numpy()
    assert np.all(same | (raw.ALLELE1.str.upper().to_numpy() == s.allele2.to_numpy()))
    af = raw.A1FREQ.astype(float).to_numpy()
    beta = raw.BETA.astype(float).to_numpy()
    aligned_af = np.where(same, af, 1-af)
    aligned_beta = np.where(same, beta, -beta)
    assert np.allclose(aligned_af, s.effect_allele_frequency, rtol=0, atol=1e-12)
    assert np.allclose(aligned_beta, s.beta, rtol=1e-10, atol=1e-12)
    assert np.allclose(raw.SE.astype(float), s.se, rtol=1e-10, atol=1e-12)
    assert np.array_equal(raw.N.astype(int), s.n)
    assert np.allclose(raw.INFO.astype(float), s['info'], rtol=0, atol=1e-12)
    assert sha(RAW) == RAW_SHA
    print('RAW_PROVENANCE_VERIFIED', len(raw), flush=True)

    offsets = {}
    with Path(str(REF)+'.bim').open() as f:
        for i, line in enumerate(f):
            v = line.split()
            if v[1] in s.index:
                assert v[1] not in offsets
                offsets[v[1]] = (i, v)
    assert set(offsets) == set(s.index)
    with Path(str(REF)+'.fam').open() as f:
        n = sum(1 for _ in f)
    assert n == 24986
    width = (n+3)//4
    rows = []
    with Path(str(REF)+'.bed').open('rb') as f:
        assert f.read(3) == b'\x6c\x1b\x01'
        for rs, row in s.iterrows():
            i, v = offsets[rs]
            assert int(v[3]) == row.position and v[4:6] == [row.allele1, row.allele2]
            f.seek(3+i*width)
            packed = np.frombuffer(f.read(width), dtype=np.uint8)
            codes = ((packed[:, None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3).ravel()[:n]
            counts = np.bincount(codes, minlength=4)
            called = n-int(counts[1])
            ac = int(2*counts[0]+counts[2])
            ref_af = ac/(2*called)
            rows.append(dict(rsid=rs, reference_mac=min(ac, 2*called-ac),
                             reference_a1_frequency=ref_af, reference_called_n=called,
                             reference_missing_rate=1-called/n))
    q = pd.DataFrame(rows).set_index('rsid', drop=False)
    q['gwas_a1_frequency'] = aligned_af
    q['source_A1FREQ'] = raw.A1FREQ.astype(float)
    q['source_ALLELE0'] = raw.ALLELE0
    q['source_ALLELE1'] = raw.ALLELE1
    q['source_ID'] = raw.ID
    q['source_MAC'] = raw.MAC.astype(float)
    q['source_INFO'] = raw.INFO.astype(float)
    q['source_frequency_matches_summary'] = True
    q['source_beta_matches_summary'] = True
    q['af_absolute_difference'] = abs(aligned_af-q.reference_a1_frequency)
    q['gwas_maf'] = np.minimum(aligned_af, 1-aligned_af)
    q['reference_maf'] = np.minimum(q.reference_a1_frequency, 1-q.reference_a1_frequency)
    q['gwas_to_reference_maf_ratio'] = q.gwas_maf / q.reference_maf
    q['source_MAC_minus_frequency_implied_MAC'] = q.source_MAC - 2*raw.N.astype(int)*np.minimum(af, 1-af)
    duplicate_list = Path(str(REF)+'.rmdup.list')
    duplicate_ids = set(duplicate_list.read_text().split())
    q['reference_id_in_rmdup_force_first_list'] = q.index.isin(duplicate_ids)
    for threshold in [20, 50]:
        q[f'keep_mac{threshold}'] = q.reference_mac.ge(threshold)
        q[f'reason_mac{threshold}'] = np.where(q[f'keep_mac{threshold}'], 'retained', f'reference_MAC_lt_{threshold}')
    old_qc = pd.read_csv(SOURCE/'ld.variant_qc.tsv', sep='\t').set_index('rsid').loc[s.index]
    assert np.allclose(q.reference_a1_frequency, old_qc.ld_a1_frequency, rtol=0, atol=1e-12)
    assert np.allclose(q.reference_missing_rate, old_qc.missing_rate, rtol=0, atol=1e-12)
    assert q.reference_missing_rate.le(.02).all() and q.reference_mac.gt(0).all()
    q.to_csv(out/'all_region_frequency_provenance.tsv.gz', sep='\t', index=False)
    focus = pd.read_csv(DIAG/'attribution/top_configuration_variant_qc.tsv', sep='\t').rsid
    q.loc[focus].to_csv(out/'top_configuration_provenance.tsv', sep='\t', index=False)
    reference_log = Path(str(REF)+'.log')
    (out/'reference_build.log').write_text(reference_log.read_text())
    assert all(stamp(Path(p)) == st for p, st in source_stamps.items())
    assert all(sha(Path(p)) == h for p, h in hashes.items())
    report = dict(status='source_and_reference_audit_passed', variants=len(s), raw_source_sha256=RAW_SHA,
                  source_sha256=hashes, source_stamps=source_stamps,
                  raw_frequency_beta_se_n_info_match=True, exact_reference_frequency_matches_saved_ld=True,
                  reference_n=n, target_reference_mac=int(q.loc[TARGET, 'reference_mac']),
                  reference_metadata_sha256={str(Path(str(REF)+ext)):sha(Path(str(REF)+ext)) for ext in ['.bim','.fam','.log']},
                  branches={f'mac{t}':dict(threshold=t, retained=int(q[f'keep_mac{t}'].sum()),
                           excluded=int((~q[f'keep_mac{t}']).sum()),
                           retained_gwas_maf_lt1pct=int((q[f'keep_mac{t}'] & q.gwas_maf.lt(.01)).sum())) for t in [20,50]},
                  source_info_values={str(k):int(v) for k,v in q.source_INFO.value_counts().items()},
                  reference_duplicate_ids_retained_force_first=int(q.reference_id_in_rmdup_force_first_list.sum()),
                  interpretation='Frequency discrepancies already exist between source GWAS and BED reference; not introduced by harmonization. Underlying genotyping/calling/cohort cause not established; INFO=1 is not proof of compatibility.',
                  selection_rule='Predeclared reference MAC thresholds only; no association/PIP/motif/AI selection; frequency discrepancy annotated, not thresholded.')
    dump(out/'summary.json', report)
    print(json.dumps({k:v for k,v in report.items() if k not in ['source_sha256','source_stamps','reference_metadata_sha256']}), flush=True)


def prepare(root):
    audit_report = json.loads((root/'audit/summary.json').read_text())
    assert audit_report['status'] == 'source_and_reference_audit_passed'
    assert all(sha(Path(p)) == h for p,h in audit_report['source_sha256'].items())
    assert stamp(SOURCE/'ld.ld') == audit_report['source_stamps'][str(SOURCE/'ld.ld')]
    q = pd.read_csv(root/'audit/all_region_frequency_provenance.tsv.gz', sep='\t')
    z = pd.read_csv(SOURCE/'finemap/input.z', sep=r'\s+')
    assert list(z.rsid) == list(q.rsid) == (SOURCE/'ld.snplist').read_text().splitlines()
    branches = []
    for threshold in [20, 50]:
        d = root/'branches'/f'mac{threshold}'
        d.mkdir(parents=True, exist_ok=False)
        ix = np.flatnonzero(q.reference_mac.ge(threshold))
        assert TARGET in set(z.iloc[ix].rsid)
        z.iloc[ix].to_csv(d/'input.z', sep=' ', index=False)
        (d/'ld.snplist').write_text(''.join(rs+'\n' for rs in z.iloc[ix].rsid))
        branches.append((d, ix, set(ix.tolist()), (d/'input.ld').open('w')))
    h = hashlib.sha256()
    try:
        with (SOURCE/'ld.ld').open('rb') as f:
            for i, line in enumerate(f):
                h.update(line)
                row = np.fromstring(line.decode(), sep=' ')
                assert len(row) == len(z) and np.isfinite(row).all()
                assert abs(row[i]-1) < 1e-12
                for d, ix, keep, handle in branches:
                    if i in keep:
                        np.savetxt(handle, row[ix][None,:], fmt='%.17g')
            assert i+1 == len(z)
    finally:
        for _, _, _, handle in branches:
            handle.close()
    assert h.hexdigest() == LD_SHA
    for d, ix, _, _ in branches:
        matrix = np.loadtxt(d/'input.ld')
        assert matrix.shape == (len(ix),len(ix)) and np.isfinite(matrix).all()
        assert np.max(abs(matrix-matrix.T)) < 1e-12
        assert np.allclose(matrix.diagonal(),1,rtol=0,atol=1e-12)
        del matrix
        dump(d/'INPUTS_READY.json', dict(variants=len(ix), source_ld_sha256=LD_SHA,
             files_sha256={name:sha(d/name) for name in ['input.z','input.ld','ld.snplist']},
             ld_transform='Principal submatrix in original allele/order; no ridge, rescaling or genotype recomputation',
             target_retained=True, selection='predeclared reference MAC sensitivity'))
    assert stamp(SOURCE/'ld.ld') == audit_report['source_stamps'][str(SOURCE/'ld.ld')]
    dump(root/'PREPARED.json', dict(branches=['mac20','mac50'], original_ld_sha256=LD_SHA))
    print('BRANCHES_READY', flush=True)


def load_metrics(root):
    path = root/'code/audit_manuscript_evidence.py'
    spec = importlib.util.spec_from_file_location('metrics', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run(root, task):
    assert (root/'PREPARED.json').exists() and 0 <= task < 12
    branch, cap, repeat = [(b,k,r) for b in ['mac20','mac50'] for k in [10,20] for r in [1,2,3]][task]
    inputs = root/'branches'/branch
    ready = json.loads((inputs/'INPUTS_READY.json').read_text())
    assert all(sha(inputs/name) == h for name,h in ready['files_sha256'].items())
    assert sha(BINARY) == BINARY_SHA
    d = root/'runs'/branch/f'k{cap}_rep{repeat}'
    d.mkdir(parents=True, exist_ok=False)
    n = int(pd.read_csv(SOURCE/'summary.tsv',sep='\t').n.median())
    names = [str(inputs/'input.z'),str(inputs/'input.ld')]+[str(d/f'output.{x}') for x in ['snp','config','cred','log']]+[str(n)]
    (d/'master').write_text('z;ld;snp;config;cred;log;n_samples\n'+';'.join(names)+'\n')
    cmd = [str(BINARY),'--sss','--in-files',str(d/'master'),'--n-causal-snps',str(cap),
           '--n-threads',os.environ.get('SLURM_CPUS_PER_TASK','8'),'--n-conv-sss','1000',
           '--prob-conv-sss-tol','0.0001','--n-iter','1000000','--n-configs-top','50000',
           '--prior-std','0.05','--corr-config','0.95','--prob-cred-set','0.95','--log']
    dump(d/'command.json',dict(command=cmd,start_ns=time.time_ns(),binary_sha256=BINARY_SHA,
         rng='separate native RNG processes; controlled independent seeds not established',
         branch=branch,cap=cap,repeat=repeat,input_manifest=ready))
    with (d/'stdout.txt').open('w') as out,(d/'stderr.txt').open('w') as err:
        subprocess.run(cmd,stdout=out,stderr=err,cwd=d,check=True)
    metrics = load_metrics(root)
    snps = pd.read_csv(d/'output.snp',sep=r'\s+')
    assert len(snps)==ready['variants'] and snps.rsid.is_unique
    assert set(snps.rsid)==set((inputs/'ld.snplist').read_text().splitlines())
    assert np.isfinite(snps.prob).all() and snps.prob.between(0,1).all()
    result = metrics.log_metrics(d/'output.log_sss')
    config = pd.read_csv(d/'output.config',sep=r'\s+')
    text = (d/'stdout.txt').read_text()+'\n'+(d/'output.log_sss').read_text()
    result.update(branch=branch,repeat=repeat,pip=float(snps.set_index('rsid').loc[TARGET,'prob']),
                  pip_sum=float(snps.prob.sum()),variants=len(snps),
                  target_sets=[s for f in d.glob('output.cred*') for s in metrics.credible(f,TARGET)],
                  negative_h2_configs=int(pd.to_numeric(config.h2,errors='coerce').lt(0).sum()) if 'h2' in config else None,
                  missing_sd_configs=int(config.sd.astype(str).str.contains(r'(?:^|,)(?:NA|NaN|nan)(?:,|$)', regex=True).sum()) if 'sd' in config else None,
                  non_positive_definite_warning='not positive' in text.lower(),
                  nan_likelihood_warning=bool(re.search(r'Log-Likelihood of configuration\s*:\s*[-+]?nan',text,re.I)),
                  config_sha256=sha(d/'output.config'),task=task)
    dump(d/'COMPLETE.json',result)
    print(json.dumps(result),flush=True)


def collect(root):
    out = root/'collection'
    out.mkdir(exist_ok=True)
    results = [json.loads(p.read_text()) for p in sorted((root/'runs').glob('*/*/COMPLETE.json'))]
    summaries = []
    all_vectors = {}
    for branch in ['mac20','mac50']:
        runs = [r for r in results if r['branch']==branch]
        vectors = []
        for r in runs:
            p=root/'runs'/branch/f"k{r['cap']}_rep{r['repeat']}"/'output.snp'
            vector = pd.read_csv(p,sep=r'\s+').set_index('rsid').prob.sort_index()
            vectors.append(vector)
            all_vectors[f"{branch}_k{r['cap']}_rep{r['repeat']}"] = vector
        ranges = pd.concat(vectors,axis=1).max(axis=1)-pd.concat(vectors,axis=1).min(axis=1) if vectors else None
        summaries.append(dict(branch=branch,completed=len(runs),expected=6,
             target_pip_min=min((r['pip'] for r in runs),default=None),target_pip_max=max((r['pip'] for r in runs),default=None),
             max_regional_pip_range=float(ranges.max()) if ranges is not None else None,
             max_posterior_at_cap=max((r['posterior_k'].get(str(r['cap']),0) for r in runs),default=None),
             runs=runs))
    old_root = BASE/'varTFBridge/manuscript_evidence_audit_20261102/runs_v2/rs144204502'
    for p in sorted(old_root.glob('*/output.snp')):
        all_vectors['original_'+p.parent.name] = pd.read_csv(p,sep=r'\s+').set_index('rsid').prob
    wide = pd.DataFrame(all_vectors)
    wide.to_csv(out/'regional_pip_comparison.tsv.gz',sep='\t',index_label='rsid',na_rep='NA')
    comparison = []
    for left,right in [('mac20','mac50'),('original','mac20'),('original','mac50')]:
        a = [c for c in wide if c.startswith(left+'_')]
        b = [c for c in wide if c.startswith(right+'_')]
        if not a or not b:
            continue
        common = wide[a+b].dropna()
        delta = pd.concat([(common[a].max(axis=1)-common[b].min(axis=1)).abs(),
                           (common[b].max(axis=1)-common[a].min(axis=1)).abs()],axis=1).max(axis=1)
        comparison.append(dict(left=left,right=right,common_variants=len(common),
             max_pairwise_absolute_pip_difference=float(delta.max()),
             interpretation='Largest difference between individual runs on common variants; no PIP averaging or imputation'))
    preservation = json.loads((root/'audit/summary.json').read_text())
    assert all(sha(Path(p))==h for p,h in preservation['source_sha256'].items())
    dump(out/'summary.json',dict(completed=len(results),expected=12,branches=summaries,cross_branch_descriptive_comparison=comparison,
         original_scientific_files_sha256_preserved=True,
         interpretation='Sensitivity branches, not automatic replacement of original PIP/QC; complete numerical/credible set review still required.'))
    print(json.dumps([dict(branch=s['branch'],completed=s['completed'],target_pip_min=s['target_pip_min'],target_pip_max=s['target_pip_max']) for s in summaries]),flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['audit','prepare','run','collect'])
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--task',type=int)
    args=parser.parse_args()
    if args.stage=='run':
        run(args.root,args.task)
    else:
        globals()[args.stage](args.root)
