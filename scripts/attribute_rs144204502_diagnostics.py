#!/usr/bin/env python3
"""Attribute numerical warnings with bounded controls; never export forced PIPs."""
import argparse
import importlib.util
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd


def main(root):
    spec = importlib.util.spec_from_file_location('diagnose', root/'code/diagnose.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    out = root/'attribution'
    out.mkdir(exist_ok=False)
    source = module.SOURCE
    z = pd.read_csv(source/'finemap/input.z',sep=r'\s+').set_index('rsid',drop=False)
    s = pd.read_csv(source/'summary.tsv',sep='\t').set_index('rsid',drop=False)
    qc = pd.read_csv(root/'results/selected_reference_qc.tsv',sep='\t').set_index('rsid')
    data = np.load(root/'results/selected_aggregate_ld.npz')
    ids = data['ids'].tolist()
    stored,native=data['stored'],data['native']
    assert stored.shape==native.shape==(len(ids),len(ids))
    assert np.isfinite(stored).all() and np.isfinite(native).all()
    old=json.loads((root/'results/diagnostic_summary.json').read_text())
    assert all(module.sha(Path(p))==h for p,h in old['source_hashes'].items())
    details=json.loads((root/'results/all_configuration_details.json').read_text())
    audit=[]
    for row in details:
        index=[ids.index(x) for x in row['members']]
        mat=stored[np.ix_(index,index)]
        ev,vec=np.linalg.eigh(mat)
        assert np.isclose(ev[0],row['min_eigenvalue'],atol=1e-12)
        zz=s.loc[row['members'],'z'].to_numpy()
        audit.append(dict(run=row['run'],rank=row['rank'],min_eigenvalue=ev[0],
            z_energy_eigen_lt1e6=float(np.sum((vec[:,ev<1e-6].T@zz)**2)),
            members_low_MAC20=[x for x in row['members'] if qc.loc[x,'reference_mac']<20]))
    module.save(out/'independent_configuration_audit.json',audit)
    # Reparse original fixed stdout and log; do not rerun or rewrite those files.
    reparsed=[]
    for p in sorted((root/'fixed_configs').iterdir()):
        text=(p/'stdout.txt').read_text()+'\n'+(p/'output.log_config').read_text()
        r=dict(case=p.name,non_positive_definite_warning='not positive' in text.lower())
        for k,pattern in [('h2',r'Regional SNP heritability\s*:\s*(\S+)'),
                          ('log10bf',r'Log10-BF of configuration\s*:\s*(\S+)')]:
            m=re.search(pattern,text);r[k]=float(m[1]) if m else None
        m=re.search(r'Posterior SD of causal effects\s*:\s*([^\n]+)',text)
        r['sd_missing_count']=sum(x.strip().lower() in {'na','nan','-nan'} for x in m[1].split(',')) if m else None
        r['nan_likelihood']=bool(re.search(r'Log-Likelihood of configuration\s*:\s*[-+]?nan',text,re.I))
        reparsed.append(r)
    pd.DataFrame(reparsed).to_csv(out/'fixed_stdout_log_reconciled.tsv',sep='\t',index=False)
    controls=[]
    for row in [r for r in details if r['rank']==1]:
        members=row['members'];kept=[x for x in members if qc.loc[x,'reference_mac']>=20]
        cases=[('omit_MAC_lt20',kept)]
        if row['run']=='k10_rep1':
            cases.extend(('omit_'+x,[v for v in members if v!=x]) for x in members if qc.loc[x,'reference_mac']<20)
        for label,subset in cases:
            index=[ids.index(x) for x in subset]
            result=module.fixed(out,row['run']+'_'+label,subset,z,stored[np.ix_(index,index)],int(s.n.median()))
            result.update(run=row['run'],control=label,retained_members=subset,
                excluded_members=[x for x in members if x not in subset],original_log10bf=row['search_log10bf'])
            controls.append(result)
    module.save(out/'fixed_omission_controls.json',controls)
    selected=sorted({v for row in details if row['rank']==1 for v in row['members']})
    bounded=qc.loc[selected].copy()
    bounded['GWAS_to_reference_AF_ratio']=bounded.gwas_a1_frequency/bounded.a1_frequency
    bounded.to_csv(out/'top_configuration_variant_qc.tsv',sep='\t')
    help_text=__import__('subprocess').run([str(module.BINARY),'--help'],capture_output=True,text=True).stdout
    help_version=re.search(r'Welcome to FINEMAP (v[\d.]+)',help_text)[1]
    run_versions={p.parent.name:json.loads(p.read_text())['version'] for p in module.SEARCH.glob('*/COMPLETE.json')}
    original_version=re.search(r'Welcome to FINEMAP (v[\d.]+)',(source/'finemap/output.log_sss').read_text())[1]
    version=dict(binary_path=str(module.BINARY),current_binary_sha256=module.sha(module.BINARY),
        help_version=help_version,original_run_log_version=original_version,new_run_log_versions=run_versions,
        interpretation='Help/log banners differ within the current binary; not evidence that original and rerun executable versions changed. Original executable checksum not established.')
    module.save(out/'version_banner_audit.json',version)
    summary=dict(status='complete',configuration_rows_checked=len(audit),fixed_omission_controls=len(controls),
        stored_native_LD_max_difference=float(np.abs(stored-native).max()),
        selected_SNPs=len(ids),original_sources_sha256_preserved=all(module.sha(Path(p))==h for p,h in old['source_hashes'].items()),
        fixed_warning_cases=[r['case'] for r in reparsed if r['non_positive_definite_warning']],
        region_cached_MAC_lt20_count=int((s.ld_minor_allele_count<20).sum()),region_total=len(s),
        top_configuration_variants=len(selected),target_reference_MAC=float(qc.loc[module.TARGET,'reference_mac']),
        controls=controls,version_audit=version,
        conclusion_scope='Diagnostic attribution only; no replacements, no GWAS SNP effect estimates or calibrated PIPs generated.')
    module.save(out/'summary.json',summary)
    module.save(root/'ATTRIBUTION_COMPLETE.json',dict(complete=True,source_preserved=summary['original_sources_sha256_preserved']))
    print(json.dumps(module.clean(summary)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True)
    main(p.parse_args().root)
