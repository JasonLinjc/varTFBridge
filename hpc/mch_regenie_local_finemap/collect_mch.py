#!/usr/bin/env python3
"""Collect preliminary three-method evidence without averaging dependent PIPs."""
import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd

from prepare import variant_keys
from prepare_mch import PILOT


def finemap_sets(directory):
    membership = defaultdict(list)
    records = []
    for path in sorted(directory.glob('output.cred*')):
        suffix = path.name.split('output.cred', 1)[1]
        if not suffix.isdigit():
            continue
        with path.open() as handle:
            first = handle.readline().strip()
        weight = float(first.rsplit('=', 1)[1])
        data = pd.read_csv(path, sep=r'\s+', comment='#')
        for col in data.columns:
            if not col.startswith('cred'):
                continue
            label = f'k{suffix}:{col}'
            for snp in data[col].dropna().astype(str):
                membership[snp].append(label)
                records.append(dict(method='FINEMAP', credible_set=label, rsid=snp, conditional_k=int(suffix), posterior_k=weight))
    return membership, records


def valid_pips(data, col):
    return data[col].notna().all() and np.isfinite(data[col]).all() and data[col].between(0,1).all() and not data.rsid.duplicated().any()


def main(root):
    manifest = pd.read_csv(root/'manifests/all_loci.tsv',sep='\t')
    wanted = set()
    for row in manifest.itertuples():
        path=root/'loci'/row.locus_id/'summary.tsv'
        if path.exists():
            data=pd.read_csv(path,sep='\t')
            wanted.update(variant_keys(data.chromosome,data.position,data.allele1,data.allele2))
    gctb = {}
    for data in pd.read_csv(PILOT/'results/MCH_hg38.forward.snpRes.gz',sep='\t',chunksize=250000):
        data['key']=variant_keys(data.Chrom,data.Position,data.A1,data.A2)
        for item in data.loc[data.key.isin(wanted),['key','Name','PIP','GelmanRubin_R']].itertuples(index=False):
            if item.key in gctb:
                raise ValueError('Duplicate canonical GCTB output key')
            gctb[item.key]=(item.Name,item.PIP,item.GelmanRubin_R)
    gsets=defaultdict(list)
    with (PILOT/'results/MCH_hg38.lcs').open() as handle:
        next(handle)
        for line in handle:
            fields=line.split()
            if len(fields)>=8:
                for snp in fields[7].split(','): gsets[snp].append(fields[0])
    skeptical=set()
    with (PILOT/'results/MCH_hg38.skepticalSNPs').open() as handle:
        for line in handle:
            if line.strip(): skeptical.add(line.split()[1])
    statuses, credible = [], []
    count=0
    with gzip.open(root/'collected/MCH_three_method_pips.tsv.gz','wt') as output:
        for row in manifest.itertuples():
            loc=root/'loci'/row.locus_id
            flags=['finemap_search_and_prior_sensitivity_review_pending', 'different_LD_reference_from_GCTB']
            info=dict(locus_id=row.locus_id, variants_raw=int(row.n_variants_raw))
            info['execution']='complete' if (loc/'execution.complete').exists() else 'failed' if (loc/'execution.failed').exists() else 'deferred_or_not_completed'
            if not (loc/'summary.tsv').exists():
                info['qc_flags']='no_prepared_LD_or_deferred'
                statuses.append(info)
                continue
            data=pd.read_csv(loc/'summary.tsv',sep='\t')
            ssets=defaultdict(list)
            data['susie_pip']=np.nan
            if (loc/'susie/pip.tsv').exists():
                ss=pd.read_csv(loc/'susie/pip.tsv',sep='\t')
                if not valid_pips(ss,'pip') or set(ss.rsid)!=set(data.rsid):
                    raise ValueError(f'Invalid SuSiE output: {loc}')
                data['susie_pip']=data.rsid.map(ss.set_index('rsid').pip)
                diag=pd.read_csv(loc/'susie/diagnostics.tsv',sep='\t',dtype=str).set_index('metric').value.to_dict()
                if diag.get('converged')!='TRUE': flags.append('susie_nonconverged')
                for key in ['causal_limit_review','boundary_review']:
                    if diag.get(key)=='TRUE': flags.append(key)
                if diag.get('rss_mismatch_status')!='computed': flags.append('rss_mismatch_diagnostic_pending_or_failed')
                elif float(diag['rss_mismatch_s'])>.1: flags.append('rss_mismatch_s_gt_0_1_review')
                sets=pd.read_csv(loc/'susie/credible_sets.tsv',sep='\t')
                for item in sets.itertuples():
                    ssets[item.rsid].append(item.credible_set)
                    credible.append(dict(locus_id=row.locus_id,method='SuSiE',credible_set=item.credible_set,
                                         rsid=item.rsid,conditional_k=None,posterior_k=None))
            else: flags.append('susie_output_missing')
            data['finemap_pip']=np.nan
            if (loc/'finemap/output.snp').exists():
                ff=pd.read_csv(loc/'finemap/output.snp',sep=r'\s+')
                if not valid_pips(ff,'prob') or set(ff.rsid)!=set(data.rsid):
                    raise ValueError(f'Invalid FINEMAP output: {loc}')
                data['finemap_pip']=data.rsid.map(ff.set_index('rsid').prob)
            else: flags.append('finemap_output_missing')
            fsets,records=finemap_sets(loc/'finemap')
            for rec in records:
                rec['locus_id']=row.locus_id
                credible.append(rec)
            if any(r['conditional_k']==10 and r['posterior_k']>.05 for r in records):
                flags.append('finemap_posterior_at_k_limit_review')
            data['key']=variant_keys(data.chromosome,data.position,data.allele1,data.allele2)
            data['gctb_name']=[gctb.get(k,(None,np.nan,np.nan))[0] for k in data.key]
            data['gctb_pip']=[gctb.get(k,(None,np.nan,np.nan))[1] for k in data.key]
            data['gctb_rhat']=[gctb.get(k,(None,np.nan,np.nan))[2] for k in data.key]
            data['gctb_skeptical']=data.gctb_name.isin(skeptical)
            data['gctb_cs_ids']=data.gctb_name.map(lambda x:','.join(gsets[x]))
            data['susie_cs_ids']=data.rsid.map(lambda x:','.join(ssets[x]))
            data['finemap_cs_ids_conditional_k']=data.rsid.map(lambda x:','.join(fsets[x]))
            data['methods_pip_ge_0_9']=data[['gctb_pip','susie_pip','finemap_pip']].ge(.9).sum(axis=1)
            data['gctb_rhat_flag']=data.gctb_pip.notna() & ((~np.isfinite(data.gctb_rhat))|data.gctb_rhat.gt(1.2))
            data['low_ld_mac_lt_20']=data.ld_minor_allele_count.lt(20)
            data['locus_id']=row.locus_id
            data['locus_qc_flags']=';'.join(flags)
            data['interpretation']='preliminary_evidence_not_confirmed_causal'
            data.to_csv(output,sep='\t',index=False,header=count==0)
            count+=len(data)
            info.update(variants_tested=len(data), both_local_methods_high_pip=int((data.susie_pip.ge(.9)&data.finemap_pip.ge(.9)).sum()),
                        all_three_high_pip=int(data.methods_pip_ge_0_9.eq(3).sum()), qc_flags=';'.join(flags))
            statuses.append(info)
    pd.DataFrame(statuses).to_csv(root/'collected/locus_status.tsv',sep='\t',index=False)
    pd.DataFrame(credible,columns=['locus_id','method','credible_set','rsid','conditional_k','posterior_k']).to_csv(
        root/'collected/local_method_credible_memberships.tsv',sep='\t',index=False)
    (root/'collected/summary.json').write_text(json.dumps(dict(loci=len(manifest),variant_rows=count,
        complete_loci=sum(r['execution']=='complete' for r in statuses),
        note='No averaging or multiplication of dependent PIPs. FINEMAP credible sets are conditional on k; compare signal-level support with QC and LD-reference differences acknowledged.'),indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    main(parser.parse_args().root)
