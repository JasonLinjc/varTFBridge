#!/usr/bin/env python3
"""Read-only source audit of unstable FINEMAP configurations; diagnostic outputs only."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

import numpy as np
import pandas as pd

BASE = Path('/__vartfbridge__/work')
SOURCE = BASE / 'erythroid14_regenie_clump_finemap_hg38_20260919/traits/MCV/loci/MCVclump_chr17_77356380_78782255'
SEARCH = BASE / 'varTFBridge/manuscript_evidence_audit_20261102/runs_v2/rs144204502'
REF = Path('/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr17_GEL')
BINARY = BASE / 'software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64'
TARGET = 'rs144204502'


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for b in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def clean(value):
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(x) for x in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def save(path, value):
    path.write_text(json.dumps(clean(value), indent=2, allow_nan=False) + '\n')


def native(ids, summary):
    wanted = set(ids)
    offsets = {}
    with Path(str(REF)+'.bim').open() as handle:
        for i, line in enumerate(handle):
            f = line.split()
            if f[1] in wanted:
                assert f[1] not in offsets
                offsets[f[1]] = (i, f)
    assert set(offsets) == wanted
    with Path(str(REF)+'.fam').open() as handle:
        n = sum(1 for _ in handle)
    assert n == 24986
    width = (n+3)//4
    matrix = np.empty((len(ids), n))
    qc = []
    with Path(str(REF)+'.bed').open('rb') as handle:
        assert handle.read(3) == b'\x6c\x1b\x01'
        for j, rs in enumerate(ids):
            i, f = offsets[rs]
            row = summary.loc[rs]
            assert int(f[3]) == int(row.position)
            assert f[4:6] == [row.allele1, row.allele2]
            handle.seek(3+i*width)
            packed = np.frombuffer(handle.read(width), dtype=np.uint8)
            codes = ((packed[:, None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3).ravel()[:n]
            dosage = np.array([2., np.nan, 1., 0.])[codes]
            missing = np.isnan(dosage)
            af = np.nanmean(dosage)/2
            ac = np.nansum(dosage)
            mac = min(ac, 2*(~missing).sum()-ac)
            dosage -= 2*af
            dosage[missing] = 0
            matrix[j] = dosage/np.linalg.norm(dosage)
            qc.append(dict(rsid=rs, a1_frequency=af, reference_mac=mac,
                           missing_rate=missing.mean(), position=row.position,
                           gwas_a1_frequency=row.effect_allele_frequency,
                           af_difference=abs(af-row.effect_allele_frequency),
                           z=row.z, gwas_n=row.n, info=row['info']))
    ld = matrix @ matrix.T
    del matrix
    np.clip(ld, -1, 1, out=ld)
    np.fill_diagonal(ld, 1)
    return ld, pd.DataFrame(qc).set_index('rsid', drop=False)


def fixed(root, label, members, z, ld, n):
    d = root/'fixed_configs'/label
    d.mkdir(parents=True)
    z.loc[members].to_csv(d/'input.z', sep=' ', index=False)
    np.savetxt(d/'input.ld', ld, fmt='%.17g')
    names = ['input.z', 'input.ld', 'output.snp', 'output.config', 'output.cred', 'output.log']
    (d/'master').write_text('z;ld;snp;config;cred;log;n_samples\n' + ';'.join(str(d/x) for x in names)+f';{n}\n')
    cmd = [str(BINARY), '--config', '--in-files', str(d/'master'), '--rsids', ','.join(members), '--prior-std', '0.05', '--log']
    with (d/'stdout.txt').open('w') as out, (d/'stderr.txt').open('w') as err:
        run = subprocess.run(cmd, stdout=out, stderr=err, cwd=d)
    log_path = d/'output.log_config'
    log_text = log_path.read_text() if log_path.exists() else ''
    # FINEMAP may leave its log incomplete after an ML warning while stdout
    # contains the posterior diagnostics. Preserve and inspect both streams.
    stdout_text = (d/'stdout.txt').read_text()
    text = stdout_text + '\n' + log_text
    result = dict(case=label, returncode=run.returncode, stderr=(d/'stderr.txt').read_text()[-1000:])
    for key, pattern in [('log10bf', r'Log10-BF of configuration\s*:\s*(\S+)'),
                         ('h2', r'Regional SNP heritability\s*:\s*(\S+)')]:
        match = re.search(pattern, text)
        result[key] = float(match[1]) if match else None
    sd = re.search(r'Posterior SD of causal effects\s*:\s*([^\n]+)', text)
    result['sd_missing_count'] = sum(x.strip().lower() in {'na','nan','-nan'} for x in sd[1].split(',')) if sd else None
    result['diagnostic_only_no_interpretable_pip'] = True
    result['reported_non_positive_definite'] = 'not positive' in text.lower()
    result['reported_nan_likelihood'] = bool(re.search(r'Log-Likelihood of configuration\s*:\s*[-+]?nan', text, re.I))
    return result


def main(root):
    out = root/'results'
    out.mkdir(parents=True, exist_ok=False)
    z = pd.read_csv(SOURCE/'finemap/input.z', sep=r'\s+').set_index('rsid', drop=False)
    s = pd.read_csv(SOURCE/'summary.tsv', sep='\t').set_index('rsid', drop=False)
    assert len(z) == 10265 and z.index.is_unique and list(z.index) == list(s.index)
    assert list(z.index) == (SOURCE/'ld.snplist').read_text().splitlines()
    assert (z[['allele1','allele2']].to_numpy() == s[['allele1','allele2']].to_numpy()).all()
    assert np.allclose(z.beta/z.se, s.z, atol=1e-7)
    n = int(s.n.median())
    originals = [SOURCE/x for x in ['finemap/input.z','summary.tsv','ld.snplist','ld.variant_qc.tsv','finemap/output.snp','finemap/output.log_sss']]
    originals += list(SEARCH.glob('*/output.config')) + list(SEARCH.glob('*/output.snp'))
    before = {str(p):sha(p) for p in originals}
    stat = (SOURCE/'ld.ld').stat()
    configs = {p.parent.name:pd.read_csv(p, sep=r'\s+', nrows=5) for p in sorted(SEARCH.glob('*/output.config'))}
    assert len(configs) == 6
    wanted = {TARGET}
    for f in configs.values():
        for config in f['config']:
            wanted.update(config.split(','))
    wanted.update(s.z.abs().nlargest(100).index)
    rng = np.random.default_rng(20261102)
    for mask in [s.ld_minor_allele_count.lt(20), s.ld_minor_allele_count.ge(20) & s.maf.lt(.01), s.maf.ge(.01)]:
        pool = s.index[mask]
        wanted.update(rng.choice(pool, min(75,len(pool)), replace=False))
    ids = [rs for rs in z.index if rs in wanted]
    positions = [z.index.get_loc(rs) for rs in ids]
    lookup = {index:j for j,index in enumerate(positions)}
    stored = np.empty((len(ids),len(ids)))
    target_row = None
    ld_hash = hashlib.sha256()
    print('READ_LD',len(ids),flush=True)
    with (SOURCE/'ld.ld').open('rb') as handle:
        for i,line in enumerate(handle):
            ld_hash.update(line)
            if i not in lookup:
                continue
            row = np.fromstring(line.decode(),sep=' ')
            assert len(row) == len(z) and np.isfinite(row).all()
            stored[lookup[i]] = row[positions]
            if z.index[i] == TARGET:
                target_row = row
    assert i+1 == len(z)
    regenerated,qc = native(ids,s)
    qc.to_csv(out/'selected_reference_qc.tsv',sep='\t',index=False)
    np.savez_compressed(out/'selected_aggregate_ld.npz',ids=np.array(ids),stored=stored,native=regenerated)
    details, scores, top = [], [], []
    for run, frame in configs.items():
        for rank,row in frame.iterrows():
            members = row['config'].split(',')
            ii = [ids.index(rs) for rs in members]
            rr = stored[np.ix_(ii,ii)]
            nn = regenerated[np.ix_(ii,ii)]
            zz = s.loc[members,'z'].to_numpy()
            eigen,vectors = np.linalg.eigh((rr+rr.T)/2)
            y = zz/np.sqrt(n-2+zz**2)
            augmented = np.block([[rr,y[:,None]],[y[None,:],np.ones((1,1))]])
            q = qc.loc[members]
            regularization = []
            for eps in [1e-8,1e-6,1e-4,1e-3]:
                reg=(1-eps)*rr+eps*np.eye(len(rr))
                precision=np.linalg.inv(reg)
                conditional=precision@zz/np.sqrt(np.diag(precision))
                regularization.append(dict(epsilon=eps,z_quadratic_over_N=zz@precision@zz/n,
                    max_abs_conditional_z=np.abs(conditional).max()))
            d=dict(run=run,rank=int(rank+1),k=len(members),members=members,
                search_log10bf=row.log10bf,search_h2=row.h2,
                search_sd_missing=sum(x in {'NA','nan','NaN'} for x in str(row['sd']).split(',')),
                min_eigenvalue=eigen[0],native_min_eigenvalue=np.linalg.eigvalsh(nn)[0],
                condition_number=np.linalg.cond(rr),near_zero_eigenvalues=int((eigen<1e-8).sum()),
                max_pair_abs_r=np.abs(rr-np.eye(len(rr))).max(),
                z_energy_near_null=float(np.sum((vectors[:,eigen<1e-8].T@zz)**2)),
                augmented_R_z_min_eigenvalue=np.linalg.eigvalsh(augmented)[0],
                reference_MAC_lt20=int((q.reference_mac<20).sum()),
                weak_marginal_z_lt3=int((np.abs(zz)<3).sum()),max_af_difference=q.af_difference.max(),
                native_stored_max_difference=np.abs(rr-nn).max(),regularization=regularization)
            details.append(d)
            if rank == 0:
                top.append({k:v for k,v in d.items() if k not in ['members','regularization']})
                for label,m,ld in [('stored',members,rr),('native',members,nn),
                    ('reversed',members[::-1],rr[::-1,::-1]),
                    ('ridge1e6',members,(1-1e-6)*rr+1e-6*np.eye(len(rr))),
                    ('ridge1e4',members,(1-1e-4)*rr+1e-4*np.eye(len(rr)))]:
                    value=fixed(root,run+'_'+label,m,z,ld,n)
                    value.update(run=run,matrix=label,original_search_log10bf=float(row.log10bf))
                    scores.append(value)
                print('CONFIG',run,json.dumps(clean(top[-1])),flush=True)
    residuals=[]
    for index in np.flatnonzero((np.abs(target_row)>=.8) & (z.index!=TARGET)):
        rs=z.index[index];corr=target_row[index]
        residuals.append(dict(rsid=rs,signed_r=corr,z=s.loc[rs,'z'],
            diagnostic_pair_residual=(s.loc[rs,'z']-corr*s.loc[TARGET,'z'])/np.sqrt(max(1-corr**2,1e-12)),
            ld_mac=s.loc[rs,'ld_minor_allele_count']))
    pd.DataFrame(top).to_csv(out/'top_configuration_diagnostics.tsv',sep='\t',index=False)
    pd.DataFrame(scores).to_csv(out/'fixed_configuration_checks.tsv',sep='\t',index=False)
    save(out/'all_configuration_details.json',details)
    save(out/'target_high_ld_diagnostics.json',residuals)
    assert all(sha(Path(p))==h for p,h in before.items())
    now=(SOURCE/'ld.ld').stat();assert now.st_size==stat.st_size and now.st_mtime_ns==stat.st_mtime_ns
    summary=dict(selected_variants=len(ids),full_region_variants=len(z),n_samples=n,
        source_hashes=before,source_LD_sha256=ld_hash.hexdigest(),input_order_and_alleles_exact=True,
        original_sources_unchanged=True,LD_stat_unchanged=True,
        selected_LD_symmetry_max=np.abs(stored-stored.T).max(),
        selected_LD_diagonal_max=np.abs(np.diag(stored)-1).max(),
        selected_stored_native_max_difference=np.abs(stored-regenerated).max(),
        config_rows=len(details),fixed_checks=len(scores),top_configs=top,
        target_reference_qc=qc.loc[TARGET].to_dict(),
        fixed_configuration_results=scores,
        caveats=['Selected-submatrix diagnostic, not full-region eigen decomposition.',
                 'External LD and GWAS covariates/N differences complicate signed-Z interpretation.',
                 'Fixed configurations force inclusion; their PIPs must not enter evidence tables.',
                 'Ridge changes are diagnostic only; no replacement scientific LD or fits.'])
    save(out/'diagnostic_summary.json',summary)
    save(root/'COMPLETE.json',dict(config_rows=len(details),fixed_checks=len(scores),source_unchanged=True))
    print('COMPLETE',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--root',type=Path,required=True)
    main(parser.parse_args().root)
