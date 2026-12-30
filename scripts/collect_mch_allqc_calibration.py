#!/usr/bin/env python3
"""Require all programs, independently audit null summaries and retain diagnostics."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from prepare_mch_allqc_enrichment import dump,sha
from prepare_mch_allqc_ld import NETWORK,read,verify_checkpoint
from run_mch_allqc_calibration import ENDPOINTS,STRATEGIES,signature


def bh(values):
    values=np.asarray(values,dtype=float)
    if not np.isfinite(values).all() or ((values<0)|(values>1)).any():
        raise ValueError('Invalid P values')
    order=np.argsort(values,kind='stable')
    ranked=values[order]*len(values)/np.arange(1,len(values)+1)
    result=np.empty(len(values))
    result[order]=np.minimum(1,np.minimum.accumulate(ranked[::-1])[::-1])
    return result


def main(args):
    verify_checkpoint(args.run/'prepared','outputs')
    programs=read(NETWORK/'programs.tsv')
    modules=read(NETWORK/'modules.tsv')
    modules=modules.loc[modules.base_edges.gt(0)]
    sig=signature(args.run)
    parts=[]
    verified=0
    for program in programs.itertuples():
        folder=args.run/'shards'/f'p{program.program_index:04d}'
        record=json.loads((folder/'COMPLETE.json').read_text())
        if record['signature']!=sig or record['human_program_id']!=program.human_program_id:
            raise ValueError('Program receipt mismatch')
        out=folder/record['attempt']
        for name,digest in record['outputs'].items():
            if sha(out/name)!=digest:
                raise ValueError('Program output changed')
        if not record['tests']:
            if modules.human_program_id.eq(program.human_program_id).any():
                raise ValueError('Missing nonempty module tests')
            continue
        frame=read(out/'tests.tsv')
        if len(frame)!=record['tests']:
            raise ValueError('Incomplete program tests')
        contribution_path=out/'unit_contributions.tsv.gz'
        try:
            contributions=read(contribution_path)
        except pd.errors.EmptyDataError:
            contributions=pd.DataFrame()
        draws=np.load(out/'null_draws.npz')
        for row in frame.itertuples():
            values=draws[row.case_id]
            n=int(row.reference_shifts)
            observed=values[0,0]
            reference=values[1:1+n,0]
            np.testing.assert_allclose(observed,row.observed,atol=1e-10)
            np.testing.assert_allclose(reference.mean(),row.null_mean,atol=1e-10)
            if len(contributions):
                selected=contributions.loc[contributions.cell.eq(row.cell)&
                    contributions.method.eq(row.method)&contributions.region_class.eq(row.region_class)&
                    contributions.strategy.eq(row.strategy)&contributions.endpoint.eq(row.endpoint)]
                observed_sum=float(selected.observed.sum())
                mean_sum=float(selected.null_mean.sum())
                positive_units=int(selected.observed.gt(0).sum())
            else:
                observed_sum,mean_sum,positive_units=0.,0.,0
            np.testing.assert_allclose(observed_sum,row.observed,atol=1e-9,rtol=1e-10)
            np.testing.assert_allclose(mean_sum,row.null_mean,atol=1e-9,rtol=1e-10)
            if positive_units!=int(row.contributing_ld_units):
                raise ValueError('Unit contribution counts disagree')
            p=(1+np.count_nonzero(reference>=observed-1e-12))/(n+1)
            np.testing.assert_allclose(p,row.p_raw_conditional,atol=1e-12)
            for col,label in ((1,'locus'),(2,'ld_unit'),(3,'chromosome')):
                remaining=max(0.,observed-values[0,col])
                reference_remaining=reference-values[1:1+n,col]
                removed=(1+np.count_nonzero(reference_remaining>=remaining-1e-12))/(n+1)
                np.testing.assert_allclose(removed,getattr(row,'p_remove_dominant_'+label),atol=1e-12)
                np.testing.assert_allclose(remaining,getattr(row,'after_remove_dominant_'+label),atol=1e-10)
            verified+=1
        parts.append(frame)
    result=pd.concat(parts,ignore_index=True)
    keys=['cell','human_program_id','method','region_class','strategy','endpoint']
    expected=set()
    for module in modules.itertuples():
        expected.update((module.cell,module.human_program_id,method,size,strategy,endpoint)
            for method in ['FINEMAP','GCTB'] for size in ['ordinary','oversized']
            for strategy in STRATEGIES for endpoint in ENDPOINTS)
    if result.duplicated(keys).any() or set(map(tuple,result[keys].to_numpy()))!=expected:
        raise ValueError('Incomplete/duplicated prespecified test family')
    result['q_raw_conditional_diagnostic']=np.nan
    result['q_after_technical_gates_diagnostic']=np.nan
    result['family_size']=0
    for _,group in result.groupby(['region_class','strategy','endpoint']):
        result.loc[group.index,'q_raw_conditional_diagnostic']=bh(group.p_raw_conditional)
        passed=group.technical_diagnostics_pass.eq(True).to_numpy()
        q=bh(np.where(passed,group.p_raw_conditional.to_numpy(),1.0))
        q[~passed]=np.nan
        result.loc[group.index,'q_after_technical_gates_diagnostic']=q
        result.loc[group.index,'family_size']=len(group)
    result['biological_exchangeability_validated']=False
    out=args.run/'results'
    out.mkdir(exist_ok=False)
    result.to_csv(out/'all_conditional_diagnostics.tsv.gz',sep='\t',index=False,na_rep='')
    grouped=result.groupby(['region_class','strategy','endpoint']).agg(
        tests=('observed','size'),positive_signal=('observed',lambda s:int((s>0).sum())),
        technical_pass=('technical_diagnostics_pass','sum'))
    grouped.to_csv(out/'family_summary.tsv',sep='\t')
    summary=dict(status='complete_independent_audit_passed',program_receipts=len(programs),
        nonempty_cell_modules=len(modules),tests=len(result),independently_reconstructed_tests=verified,
        ld_summary=json.loads((args.run/'prepared/summary.json').read_text()),
        family_summary=grouped.reset_index().to_dict('records'),
        claim='Conditional spatial diagnostics only; no validated biological/causal FDR.',
        prior_results_modified=False)
    dump(out/'summary.json',summary)
    dump(out/'COMPLETE.json',dict(outputs={p.name:sha(p) for p in out.iterdir() if p.is_file()}))
    print(json.dumps({k:v for k,v in summary.items() if k not in ['ld_summary','family_summary']},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',type=Path,required=True)
    main(parser.parse_args())
