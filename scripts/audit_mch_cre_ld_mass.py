#!/usr/bin/env python3
"""Reconstruct every network PIP union from coordinates and immutable SNP data."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd


def main(root):
    base=Path('/__vartfbridge__/work/varTFBridge')
    meta=json.loads((root/'summary.json').read_text())
    data=pd.read_csv(base/'foodie_mch_allqc_ld_calibration_20261025/prepared/accessible_variants.tsv.gz',
                     sep='\t',keep_default_na=False,na_values=[''],dtype={'hg38_chrom':str})
    data=data.loc[data.K562_accessible & ~data.oversized]
    if meta.get('exclude_coding'):
        excluded=pd.read_csv(root/'excluded_coding_snvs.tsv.gz',sep='\t').variant_key
        data=data.loc[~data.variant_key.isin(excluded)]
    data=data.reset_index(drop=True)
    assert len(data)==meta['accessible_snvs']
    table=pd.read_csv(root/'network_feasibility.tsv.gz',sep='\t',dtype={'ld_threshold':str})
    targets=pd.read_csv(root/'network_target_control_counts.tsv.gz',sep='\t',dtype={'ld_threshold':str})
    pairs=pd.read_csv(root/'network_allocated_pairs.tsv.gz',sep='\t',dtype={'ld_threshold':str})
    key=['program','method','ld_threshold','unit','matching']
    target_groups={k:g for k,g in targets.groupby(key)}
    pair_groups={k:g for k,g in pairs.groupby(key)}
    checked=0
    for method in ['FINEMAP','GCTB']:
        for threshold in ['0.1','0.2']:
            units=pd.read_csv(root/f'{method}_r2{threshold}_CRE_units.tsv.gz',sep='\t')
            cre_ids={}
            ld_ids={}
            for chrom,g in units.groupby('chrom'):
                subset=data.loc[data.hg38_chrom.eq(chrom[3:])&data[method+'_qc_eligible']]
                pos=subset.hg38_pos.to_numpy()-1
                ids=subset.index.to_numpy()
                for row in g.itertuples():
                    chosen=set(ids[(pos>=row.start)&(pos<row.end)])
                    assert len(chosen)==row.n_snps
                    cre_ids[row.unit_id]=chosen
                    ld_ids.setdefault(row.ld,set()).update(chosen)
            pip=data[method+'_eligible_pip'].to_numpy()
            for row in table.loc[table.method.eq(method)&table.ld_threshold.eq(threshold)].itertuples():
                k=tuple(getattr(row,c) for c in key)
                group=target_groups.get(k)
                if group is None:
                    assert row.endpoint_snvs==0 and row.endpoint_mass==0
                    checked+=1
                    continue
                mapping=cre_ids if row.unit=='CRE' else ld_ids
                union=set().union(*(mapping[x] for x in group.target))
                total=float(pip[list(union)].sum())
                assert len(union)==row.endpoint_snvs
                np.testing.assert_allclose(total,row.endpoint_mass,rtol=1e-10,atol=1e-12)
                for n in [1,5,10]:
                    chosen=group.loc[group.control_ld.ge(n),'target']
                    ids=set().union(*(mapping[x] for x in chosen)) if len(chosen) else set()
                    ratio=float(pip[list(ids)].sum())/total if total>0 else np.nan
                    np.testing.assert_allclose(ratio,getattr(row,f'mass_fraction_{n}ld'),equal_nan=True,atol=1e-12)
                allocated=pair_groups.get(k)
                if allocated is not None:
                    union_alloc=set().union(*(mapping[x] for x in allocated.target))
                    ratio=float(pip[list(union_alloc)].sum())/total if total>0 else np.nan
                    np.testing.assert_allclose(ratio,row.allocated_mass_fraction,equal_nan=True,atol=1e-12)
                if total>0:
                    contributions=data.loc[list(union)].groupby('locus_unit_r2_'+threshold)[method+'_eligible_pip'].sum()
                    np.testing.assert_allclose(contributions.max()/total,row.dominant_ld_mass_share,atol=1e-12)
                checked+=1
    assert checked==4512
    summary=dict(status='coordinate_union_mass_audit_passed',network_rows_checked=checked,
                 exclude_coding=meta.get('exclude_coding',False),scope='All network rows, union mass, coverage, allocation mass and dominance')
    path=root.parent/'coordinate_mass_audit.json'
    with path.open('x') as f:json.dump(summary,f,indent=2)
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results',type=Path,required=True)
    main(p.parse_args().results)
