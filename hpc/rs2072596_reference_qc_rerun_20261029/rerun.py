#!/usr/bin/env python3
"""Preserved-source, two-reference QC rerun for the rs2072596 MCH region."""
import argparse
from collections import defaultdict
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd

BASE = Path('/__vartfbridge__/work')
SEARCH = BASE / 'varTFBridge/rs2072596_mch_sensitivity_20261026'
DIAGNOSTIC = BASE / 'varTFBridge/rs2072596_ld_diagnostic_20261029'
SOURCE = BASE / 'mch_regenie_clump_susie_finemap_hg38_20260918/loci/MCHclump_chr19_9671411_16642797'
ORIGINAL_GWAS = BASE / 'mch_regenie_paired_hg19_hg38_20260908/source/MCH.site_all_site_all_var_result.2025-08-06.txt'
REFERENCES = {
    'gel_qc': Path('/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr19_GEL'),
    'wgs_qc': Path('/__vartfbridge__/references/public_data/UKB_Random25K_Unrelated_EUR_reference/chr19'),
}
BINARY = BASE / 'software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64'
TARGET = 'rs2072596'
FOCUS = [TARGET, 'rs80326512', 'rs62108401', 'rs62108403']
TASKS = [(branch, cap, rep) for cap in (10, 20, 30) for rep in (1, 2, 3)
         for branch in ('wgs_qc', 'gel_qc')]
sys.path.insert(0, str(SEARCH / 'code'))
from sensitivity import credible_sets, parse_log, read_snps  # noqa: E402
sys.path.insert(0, str(DIAGNOSTIC / 'code'))
from diagnose import decode, fixed_score  # noqa: E402


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(16*1024*1024), b''):
            h.update(b)
    return h.hexdigest()


def save(path, value):
    text = json.dumps(value, indent=2, allow_nan=False) + '\n'
    with path.open('x') as f:
        f.write(text)


def key(pos, a, b):
    return int(pos), tuple(sorted((str(a), str(b))))


def reference_qc(branch, summary, out):
    prefix = REFERENCES[branch]
    n = sum(1 for _ in Path(str(prefix)+'.fam').open())
    wanted = {key(row.position, row.allele1, row.allele2): row.rsid
              for row in summary.itertuples()}
    matches = defaultdict(list)
    with Path(str(prefix)+'.bim').open() as f:
        for index, line in enumerate(f):
            fields = line.split()
            k = key(fields[3], fields[4], fields[5])
            if k in wanted:
                matches[wanted[k]].append((index, fields))
    ordered = [rs for rs in summary.index if len(matches[rs]) == 1]
    genotypes = np.empty((len(ordered), n)) if branch == 'wgs_qc' else None
    width = (n+3)//4
    rows, matrix_index = [], {}
    with Path(str(prefix)+'.bed').open('rb') as f:
        assert f.read(3) == b'\x6c\x1b\x01'
        for i, rs in enumerate(ordered):
            index, fields = matches[rs][0]
            record = summary.loc[rs]
            f.seek(3+index*width)
            x = decode(f.read(width), n)
            flipped = fields[4] != record.allele1
            if flipped:
                assert fields[5] == record.allele1
                x = 2-x
            finite = np.isfinite(x)
            total = float(np.nansum(x))
            af = total/(2*int(finite.sum())) if finite.any() else None
            mac = min(total, 2*int(finite.sum())-total)
            norm = 0.
            if af is not None:
                x -= 2*af
                x[~finite] = 0
                norm = float(np.sqrt(np.sum(x*x)))
            pg = float(record.effect_allele_frequency)
            if af is not None:
                mg, mr = min(pg, 1-pg), min(af, 1-af)
                ratio = max(mg, mr)/max(min(mg, mr), 1e-12)
                diff = abs(pg-af)
            else:
                ratio, diff = None, None
            flags = dict(
                low_reference_MAC=mac < 20,
                missingness_gt_002=float((~finite).mean()) > .02,
                monomorphic=norm == 0,
                AF_absolute_gt_01=diff is None or diff > .1,
                severe_AF_discordance=diff is None or (diff > .01 and ratio > 2),
            )
            passed = not any(flags.values())
            rows.append(dict(rsid=rs, reference_id=fields[1], reference_n=n,
                             reference_AF=af, reference_MAC=mac,
                             reference_missingness=float((~finite).mean()),
                             reference_to_GWAS_allele_swap=flipped,
                             GWAS_AF=pg, AF_absolute_difference=diff,
                             minor_AF_fold_difference=ratio, qc_pass=passed, **flags))
            if genotypes is not None:
                matrix_index[rs] = i
                genotypes[i] = x/norm if norm else 0
            if i % 10000 == 0:
                print('REFERENCE_QC', branch, i, len(ordered), flush=True)
    for rs in summary.index:
        if len(matches[rs]) != 1:
            rows.append(dict(rsid=rs, qc_pass=False,
                             availability='not_present' if not matches[rs] else 'ambiguous_reference_key'))
    qc = pd.DataFrame(rows).set_index('rsid', drop=False).loc[summary.index]
    qc.to_csv(out/'all_variant_QC.tsv.gz', sep='\t', index=False)
    keep = list(qc.index[qc.qc_pass])
    selected = summary.loc[keep].copy()
    assert TARGET in keep and len(keep) > 1000
    selected.to_csv(out/'summary.tsv', sep='\t', index=False)
    zcols = ['rsid','chromosome','position','allele1','allele2','maf','beta','se']
    selected[zcols].to_csv(out/'input.z', sep=' ', index=False)
    if branch == 'wgs_qc':
        selected_x = genotypes[[matrix_index[rs] for rs in keep]]
        del genotypes
        r = selected_x @ selected_x.T
        del selected_x
        np.clip(r, -1, 1, out=r)
        np.fill_diagonal(r, 1)
    else:
        indices = np.array([summary.index.get_loc(rs) for rs in keep])
        lookup = {int(index): i for i, index in enumerate(indices)}
        r = np.empty((len(keep), len(keep)))
        with (SOURCE/'ld.ld').open('rb') as f:
            for index, line in enumerate(f):
                if index in lookup:
                    row = np.fromstring(line.decode(), sep=' ')
                    assert len(row) == len(summary)
                    r[lookup[index]] = row[indices]
    assert np.isfinite(r).all() and np.max(np.abs(np.diag(r)-1)) < 1e-10
    print('WRITE_LD', branch, len(keep), flush=True)
    np.save(out/'aggregate_LD.npy', r)
    np.savetxt(out/'input.ld', r, fmt='%.17g')
    del r
    metrics = dict(branch=branch, reference=str(prefix), reference_n=n,
                   original_universe=len(summary), reference_available_unique=len(ordered),
                   qc_retained=len(keep), excluded=len(summary)-len(keep),
                   exclusions_overlapping={k:int(qc[k].fillna(False).sum()) for k in flags},
                   focus=json.loads(qc.loc[FOCUS].to_json(orient='records')),
                   input_z_sha256=sha(out/'input.z'), ld_sha256=sha(out/'input.ld'),
                   inherited_reference_filter='GEL imputed BED --maf 0.0001' if branch=='gel_qc'
                       else 'DRAGEN WGS PASS BED --maf 0.001; variants absent from this reference remain unavailable',
                   matrix_source='Original exact submatrix' if branch=='gel_qc'
                       else 'Mean-imputed centered unit-norm signed A1 genotype Gram, recomputed in RAM',
                   reference_metadata={ext:dict(bytes=Path(str(prefix)+ext).stat().st_size,
                                              mtime_ns=Path(str(prefix)+ext).stat().st_mtime_ns)
                                       for ext in ['.bed','.bim','.fam']})
    save(out/'manifest.json', metrics)
    return metrics


def prepare(root):
    frozen = json.loads((SEARCH/'inputs/manifest.json').read_text())
    assert all(sha(SOURCE/name)==value for name,value in frozen['source_hashes'].items())
    original_sha = sha(ORIGINAL_GWAS)
    assert original_sha == 'e3be2092646164384585251fb0261051c7ec97f97860f4b2870f553f4a6df78e'
    summary = pd.read_csv(SOURCE/'summary.tsv', sep='\t').set_index('rsid',drop=False)
    assert list(summary.index)==(SOURCE/'ld.snplist').read_text().splitlines()
    assert len(summary)==41746
    positions = set(summary.loc[FOCUS,'position'].astype(str))
    found=[]
    for chunk in pd.read_csv(ORIGINAL_GWAS, sep='\t', dtype=str, keep_default_na=False, chunksize=250000):
        found.extend(chunk[(chunk.CHROM=='19')&chunk.GENPOS.isin(positions)].to_dict('records'))
        if {x['GENPOS'] for x in found}==positions:
            break
    provenance = dict(original_GWAS=str(ORIGINAL_GWAS), original_GWAS_sha256=original_sha,
                      focus_original_GWAS_rows=found,
                      GEL_reference_log=Path(str(REFERENCES['gel_qc'])+'.log').read_text(),
                      WGS_reference_log=Path(str(REFERENCES['wgs_qc'])+'.log').read_text(),
                      source_pipeline_interpretation='GWAS DRAGEN IDs; GEL reference is explicitly field 21008 imputation converted to hard-call BED; '
                          'WGS reference explicitly derives from field 24308 DRAGEN PASS calls. Original GEL dosage BGEN is not locally available in these reference directories, '
                          'so imputation versus conversion contributions are not separated.',
                      binary_sha256=sha(BINARY), preserved_source_hashes=frozen['source_hashes'])
    save(root/'source_provenance.json', provenance)
    branch_metrics=[]
    for branch in ['wgs_qc','gel_qc']:
        out=root/'branches'/branch
        out.mkdir(parents=True)
        branch_metrics.append(reference_qc(branch,summary,out))
    tasks=[]
    for index,(branch,cap,rep) in enumerate(TASKS):
        out=root/'runs'/f'{branch}_k{cap}_rep{rep}'
        out.mkdir(parents=True)
        inputs=root/'branches'/branch
        paths=[inputs/'input.z',inputs/'input.ld',out/'output.snp',out/'output.config',out/'output.cred',out/'output.log']
        (out/'master').write_text('z;ld;snp;config;cred;log;n_samples\n'+';'.join(map(str,paths))+';469407\n')
        tasks.append(dict(index=index,branch=branch,cap=cap,replicate=rep))
    pd.DataFrame(tasks).to_csv(root/'tasks.tsv',sep='\t',index=False)
    g=pd.read_csv(root/'branches/gel_qc/input.z',sep=r'\s+',usecols=['rsid'])
    w=pd.read_csv(root/'branches/wgs_qc/input.z',sep=r'\s+',usecols=['rsid'])
    save(root/'PREPARED.json',dict(branches=branch_metrics,tasks=18,
                                 common_retained_variants=len(set(g.rsid)&set(w.rsid)),
                                 comparison_caveat='Reference sample sizes, genotyping platforms, availability and QC-retained SNP sets differ. '
                                     'Cross-branch PIP changes cannot be attributed solely to reference LD. No absence is replaced by PIP=0.'))
    print('PREPARED',json.dumps([(m['branch'],m['qc_retained']) for m in branch_metrics]),flush=True)


def run(root,index):
    branch,cap,rep=TASKS[index]
    out=root/'runs'/f'{branch}_k{cap}_rep{rep}'
    if list(out.glob('output.*')):
        raise RuntimeError('Existing outputs preserved; use a new run directory')
    cmd=[str(BINARY),'--sss','--in-files',str(out/'master'),'--n-causal-snps',str(cap),
         '--n-threads',os.environ['SLURM_CPUS_PER_TASK'],'--n-conv-sss','1000',
         '--prob-conv-sss-tol','0.0001','--n-iter','1000000','--n-configs-top','50000',
         '--prior-std','0.05','--corr-config','0.95','--prob-cred-set','0.95','--log']
    save(out/'command.json',dict(command=cmd,job=os.environ.get('SLURM_JOB_ID'),
                               rng='Fresh native FINEMAP process; no seed CLI exposed'))
    with (out/'stdout.txt').open('x') as so,(out/'stderr.txt').open('x') as se:
        p=subprocess.run(cmd,stdout=so,stderr=se,cwd=out)
    if p.returncode:
        save(out/'FAILED.json',dict(returncode=p.returncode))
        raise SystemExit(p.returncode)
    inputs=root/'branches'/branch
    z=pd.read_csv(inputs/'input.z',sep=r'\s+').set_index('rsid',drop=False)
    snps=read_snps(out/'output.snp',z.index)
    metrics=parse_log(out/'output.log_sss')
    target_sets=credible_sets(out/f"output.cred{metrics['map_k']}")
    r=np.load(inputs/'aggregate_LD.npy',mmap_mode='r')
    configs=pd.read_csv(out/'output.config',sep=r'\s+',nrows=5)
    checks=[]
    for rank,row in configs.iterrows():
        ids=row['config'].split(',');ii=[z.index.get_loc(rs) for rs in ids]
        matrix=r[np.ix_(ii,ii)]
        zz=(z.loc[ids,'beta']/z.loc[ids,'se']).to_numpy()
        corr=zz/np.sqrt(469407-2+zz*zz)
        augmented=np.block([[matrix,corr[:,None]],[corr[None,:],np.ones((1,1))]])
        checks.append(dict(rank=int(rank+1),condition_number=float(np.linalg.cond(matrix)),
                           minimum_eigenvalue=float(np.linalg.eigvalsh(matrix)[0]),
                           augmented_min_eigenvalue=float(np.linalg.eigvalsh(augmented)[0]),
                           posterior_sd_NA_count=sum(x=='NA' for x in str(row['sd']).split(','))))
        if rank==0:
            fixed=fixed_score(root,f'{branch}_k{cap}_rep{rep}_best',ids,z,matrix)
            log=(root/'fixed_configuration_checks'/fixed['case']/'output.log_config').read_text()
            import re
            match=re.search(r'Log-Likelihood of configuration\s*:\s*([^\s]+)',log)
            metrics['best_configuration_finite_log_likelihood']=bool(match and np.isfinite(float(match.group(1))))
    metrics.update(branch=branch,cap=cap,replicate=rep,target_pip=float(snps.loc[TARGET,'prob']),
                   variants=len(snps),target_map_model_credible_sets=target_sets,
                   top_five_configuration_diagnostics=checks,
                   numerical_configurations_ok=all(x['minimum_eigenvalue']>1e-8 and x['condition_number']<1e8
                                                  and x['augmented_min_eigenvalue']>=-1e-8
                                                  and x['posterior_sd_NA_count']==0 for x in checks),
                   config_sha256=sha(out/'output.config'))
    save(out/'COMPLETE.json',metrics)
    print('COMPLETE',json.dumps({k:v for k,v in metrics.items() if k not in ['posterior_k','top_five_configuration_diagnostics']}),flush=True)


def collect(root):
    out=root/'comparison';out.mkdir()
    prepared=json.loads((root/'PREPARED.json').read_text())
    records=[];missing=[]
    for branch,cap,rep in TASKS:
        path=root/'runs'/f'{branch}_k{cap}_rep{rep}'/'COMPLETE.json'
        if path.exists():records.append(json.loads(path.read_text()))
        else:missing.append(path.parent.name)
    summaries=[]
    for branch in REFERENCES:
        rr=[x for x in records if x['branch']==branch]
        per_cap=[]
        for cap in [10,20,30]:
            cc=[x for x in rr if x['cap']==cap]
            if cc:per_cap.append(dict(cap=cap,completed=len(cc),PIP_min=min(x['target_pip'] for x in cc),
                                      PIP_max=max(x['target_pip'] for x in cc),
                                      posterior_at_cap_max=max(x['posterior_at_cap'] for x in cc),
                                      numerical_configurations_ok=all(x['numerical_configurations_ok'] and x['best_configuration_finite_log_likelihood'] for x in cc)))
        high=[x for x in rr if x['cap']>10]
        jaccards=[]
        import itertools
        for a,b in itertools.combinations(high,2):
            aa=set().union(*(set(s['members']) for s in a['target_map_model_credible_sets']))
            bb=set().union(*(set(s['members']) for s in b['target_map_model_credible_sets']))
            jaccards.append(len(aa&bb)/len(aa|bb) if aa|bb else 0)
        screen=dict(complete=len(rr)==9,searches_converged=len(rr)==9 and all(x['search_converged'] for x in rr),
                    larger_cap_not_saturated=len(high)==6 and all(x['posterior_at_cap']<.05 for x in high),
                    numerical_checks_pass=len(rr)==9 and all(x['numerical_configurations_ok'] and x['best_configuration_finite_log_likelihood'] for x in rr),
                    larger_cap_PIP_span_at_most_005=len(high)==6 and max(x['target_pip'] for x in high)-min(x['target_pip'] for x in high)<=.05,
                    larger_cap_PIP_min_09=len(high)==6 and all(x['target_pip']>=.9 for x in high),
                    target_CS_jaccard_at_least_08=len(jaccards)==15 and min(jaccards)>=.8)
        summaries.append(dict(branch=branch,cap_summaries=per_cap,screen=screen,
                              prespecified_sensitivity_pass=all(screen.values())))
    frozen=json.loads((SEARCH/'inputs/manifest.json').read_text())
    assert all(sha(SOURCE/name)==value for name,value in frozen['source_hashes'].items())
    save(out/'summary.json',dict(completed=len(records),expected=18,missing=missing,
                                branches=summaries,reference_manifests=prepared['branches'],
                                caveat=prepared['comparison_caveat'],original_results_and_QC_unchanged=True,
                                decision='Passing computational sensitivity is not TF binding, CRE targeting or allele-specific validation; no automatic priority override.'))
    save(out/'all_run_metrics.json',records)
    print('COLLECTED',len(records),'EXPECTED',18,flush=True)
    if missing:raise SystemExit('Incomplete searches preserved; see summary')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['prepare','run','collect'])
    p.add_argument('--root',type=Path,required=True)
    args=p.parse_args()
    if args.mode=='prepare':prepare(args.root)
    elif args.mode=='run':run(args.root,int(os.environ['SLURM_ARRAY_TASK_ID']))
    else:collect(args.root)
