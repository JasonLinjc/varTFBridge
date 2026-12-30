#!/usr/bin/env python3
"""Collect full matched families with K562 primary and immutable spatial comparison."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from prepare_mch_allqc_enrichment import CELLS, METHODS, dump, sha
from prepare_mch_allqc_ld import NETWORK, read
from run_mch_gc_binding_matched import OLD, SETTINGS, ENDPOINTS, STRATEGIES, input_signature
from collect_mch_allqc_calibration import bh


NULLABLE_NUMERIC = (
    'dominant_locus_share', 'hit_count_ratio', 'maf_abs_smd', 'gc_abs_smd',
    'binding_abs_smd', 'movable_target_fraction', 'movable_statistic_fraction',
    'rematched_movable_target_fraction', 'rematched_movable_statistic_fraction',
    'max_abs_mutation_fraction_difference',
)


def normalize_diagnostics(frame):
    """Restore numeric missing values without treating text IDs or missing PIP as zero."""
    frame = frame.copy()
    for column in NULLABLE_NUMERIC:
        frame[column] = pd.to_numeric(frame[column].replace('', np.nan), errors='raise')
    for column in ('matching_readiness_pass', 'rematched_readiness_pass',
                   'joint_bin_histogram_fixed'):
        if not pd.api.types.is_bool_dtype(frame[column]):
            raise ValueError('Expected explicit boolean column: ' + column)
    return frame


def main(args):
    out = args.output if args.output is not None else args.run/'results'
    if out.exists():
        raise FileExistsError('Refusing to overwrite collection: ' + str(out))
    signature = input_signature()
    programs = read(NETWORK/'programs.tsv')
    modules = read(NETWORK/'modules.tsv')
    modules = modules.loc[modules.base_edges.gt(0)]
    parts = []
    verified = 0
    for program in programs.itertuples():
        folder = args.run/'shards'/f'p{program.program_index:04d}'
        record = json.loads((folder/'COMPLETE.json').read_text())
        if record['signature'] != signature or record['k562_only']:
            raise ValueError('Incomplete/changed matched program')
        if record['source_receipt_sha256'] != sha(OLD/'shards'/f'p{program.program_index:04d}'/'COMPLETE.json'):
            raise ValueError('Changed spatial source program')
        out = folder/record['attempt']
        for name,digest in record['outputs'].items():
            if sha(out/name) != digest:
                raise ValueError('Matched output checksum mismatch')
        if not record['tests']:
            if modules.human_program_id.eq(program.human_program_id).any():
                raise ValueError('Missing eligible module tests')
            continue
        frame = normalize_diagnostics(read(out/'matched_tests.tsv'))
        if len(frame) != record['tests']:
            raise ValueError('Incomplete test rows')
        values = np.load(out/'null_draws.npz')
        support = read(out/'unit_support.tsv.gz')
        strata = read(out/'matching_strata.tsv.gz')
        for row in frame.itertuples():
            d = values[row.case_id]
            n = int(row.reference_shifts)
            np.testing.assert_allclose(d[0,0],row.observed,atol=1e-9)
            p = (1+np.count_nonzero(d[1:1+n,0]>=d[0,0]-1e-12))/(n+1)
            np.testing.assert_allclose(p,row.p_raw_conditional,atol=1e-12)
            for col,label in ((1,'locus'),(2,'ld_unit'),(3,'chromosome')):
                remaining = max(0.,d[0,0]-d[0,col])
                p = (1+np.count_nonzero(d[1:1+n,0]-d[1:1+n,col]>=remaining-1e-12))/(n+1)
                np.testing.assert_allclose(p,getattr(row,'p_remove_dominant_'+label),atol=1e-12)
            p = (1+np.count_nonzero(d[1:1+n,4]>=d[0,4]-1e-12))/(n+1)
            np.testing.assert_allclose(p,row.rematched_p_remove_dominant_locus,atol=1e-12)
            np.testing.assert_allclose(d[0,4],row.rematched_remaining_observed,atol=1e-9)
            s = support.loc[support.case_id.eq(row.case_id)]
            np.testing.assert_allclose(s.observed_mass.sum(),row.observed,atol=1e-9)
            if int(s.target_snvs.sum()) != row.observed_hit_snvs:
                raise ValueError('Target counts inconsistent')
            b = strata.loc[strata.case_id.eq(row.case_id)]
            gc_width,binding_width = SETTINGS[row.matching_setting]
            if (b.gc_max-b.gc_min > (gc_width-1)/51+1e-10).any():
                raise ValueError('GC caliper violated')
            if (b.binding_max-b.binding_min > binding_width+1e-10).any():
                raise ValueError('Binding caliper violated')
            if not row.joint_bin_histogram_fixed:
                raise ValueError('Bin histograms not fixed')
            verified += 1
        parts.append(frame)
    result = pd.concat(parts,ignore_index=True)
    keys = ['cell','human_program_id','method','endpoint','region_class','strategy','matching_setting']
    expected = {(m.cell,m.human_program_id,method,endpoint,size,strategy,setting)
                for m in modules.itertuples() for method in METHODS for endpoint in ENDPOINTS
                for size in ('ordinary','oversized') for strategy in STRATEGIES for setting in SETTINGS}
    if result.duplicated(keys).any() or set(map(tuple,result[keys].to_numpy())) != expected:
        raise ValueError('Incomplete matched test families')
    result['q_role_family_diagnostic'] = np.nan
    result['role_family_size'] = 0
    result['q_three_cell_endpoint_diagnostic'] = np.nan
    # Primary ordinary strict/chromosome K562 family pools BOTH endpoints;
    # comparison cells are not independent replications or negative controls.
    for _, group in result.groupby(['cell_role','region_class','strategy','matching_setting']):
        valid = group.matching_readiness_pass.to_numpy(dtype=bool)
        q = bh(np.where(valid,group.p_raw_conditional.to_numpy(),1.))
        q[~valid] = np.nan
        result.loc[group.index,'q_role_family_diagnostic'] = q
        result.loc[group.index,'role_family_size'] = len(group)
    for _, group in result.groupby(['region_class','strategy','matching_setting','endpoint']):
        valid = group.matching_readiness_pass.to_numpy(dtype=bool)
        q = bh(np.where(valid,group.p_raw_conditional.to_numpy(),1.))
        q[~valid] = np.nan
        result.loc[group.index,'q_three_cell_endpoint_diagnostic'] = q
    spatial_complete = json.loads((OLD/'results/COMPLETE.json').read_text())
    for name,digest in spatial_complete['outputs'].items():
        if sha(OLD/'results'/name) != digest:
            raise ValueError('Changed full spatial collection')
    spatial = read(OLD/'results/all_conditional_diagnostics.tsv.gz')
    join = ['cell','human_program_id','method','endpoint','region_class','strategy']
    columns = join+['q_raw_conditional_diagnostic','q_after_technical_gates_diagnostic']
    comparison = spatial[columns].rename(columns={c:'spatial_'+c for c in columns if c not in join})
    result = result.merge(comparison,on=join,how='left',validate='many_to_one')
    if len(result) != len(expected):
        raise ValueError('Comparison merge altered rows')
    result['distributed_matched_conditional_diagnostic'] = (
        result.matching_readiness_pass & result.q_role_family_diagnostic.le(.05) &
        result.rematched_readiness_pass & result.rematched_p_remove_dominant_locus.le(.05) &
        result.contributing_loci.ge(3) & result.dominant_locus_share.le(.5))
    out = args.output if args.output is not None else args.run/'results'
    out.mkdir(parents=True, exist_ok=False)
    result.to_csv(out/'matched_spatial_comparison.tsv.gz',sep='\t',index=False,na_rep='')
    primary = result.loc[result.cell.eq('K562') & result.region_class.eq('ordinary') &
                         result.strategy.eq('chromosome') & result.matching_setting.eq('strict')]
    summary = dict(status='complete_independent_audit_passed',program_receipts=len(programs),
        tests=len(result),independently_checked_tests=verified,
        k562_primary_tests=len(primary),k562_matching_ready=int(primary.matching_readiness_pass.sum()),
        k562_distributed_conditional_diagnostics=int(primary.distributed_matched_conditional_diagnostic.sum()),
        prior_results_modified=False,
        claim='Conditional matched annotation sensitivity; no biological or causal FDR certification.')
    dump(out/'summary.json',summary)
    dump(out/'COMPLETE.json',dict(outputs={p.name:sha(p) for p in out.iterdir() if p.is_file()}))
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',type=Path,required=True)
    parser.add_argument('--output',type=Path,help='New collection directory; never overwrite old results.')
    main(parser.parse_args())
