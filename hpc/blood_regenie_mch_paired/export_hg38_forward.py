#!/usr/bin/env python3
"""Export resolved hg38-forward allele labels without changing their effects."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import numpy as np
import pandas as pd
from harmonization import reverse_complement


def forward_rows(frame, orientation):
    if not np.array_equal(frame.Name, orientation.ID):
        raise ValueError('Output and orientation ledger order differ')
    valid = orientation.mapping_status.eq('resolved')
    result = frame.loc[valid].copy()
    reverse = orientation.loc[valid, 'strand'].astype(int).eq(-1)
    for col in ['A1','A2']:
        result.loc[reverse, col] = result.loc[reverse,col].map(reverse_complement)
    return result


def main(root, trait='MCH'):
    counts=Counter()
    output=root/f'results/{trait}_hg38.forward.snpRes.gz'
    if output.exists():
        raise FileExistsError(output)
    ledger=pd.read_csv(root/'qc/reference_orientation.tsv.gz',sep='\t',dtype=str,chunksize=250000)
    with gzip.open(output,'xt') as handle:
        for df in pd.read_csv(root/f'results/{trait}_hg38.snpRes',sep=r'\s+',dtype=str,chunksize=250000):
            orient=next(ledger)
            out=forward_rows(df,orient)
            out.to_csv(handle,sep='\t',index=False,header=counts['input_rows']==0)
            counts['input_rows']+=len(df)
            counts['exported_rows']+=len(out)
            counts['unresolved_rows_excluded']+=len(df)-len(out)
        if next(ledger,None) is not None:
            raise ValueError('Extra orientation ledger rows')
    (root/'qc/hg38_forward_export.json').write_text(json.dumps(dict(counts),indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--trait', default='MCH')
    args = parser.parse_args()
    main(args.root, args.trait)
