#!/usr/bin/env python3
"""GWAS-only MCH clumping; reuse frozen native-hg38 local-method helpers."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import numpy as np
import pandas as pd

import prepare_mch as prep
from prepare import RAW_COLS, sha256, validate_raw
import submit_mch

PLINK = '/__vartfbridge__/shared/software/Miniconda3/envs/GWAS/bin/plink'
REGION_COLS = ['chrom', 'start', 'end', 'locus_id']


def split(root):
    if (root/'regions.tsv').exists() or list((root/'raw').glob('*.tsv')):
        raise FileExistsError('Source split already started; inspect before recovery')
    if sha256(prep.SOURCE) != prep.SOURCE_SHA:
        raise ValueError('MCH source checksum mismatch')
    seen, bounds, qc = set(), {}, Counter()
    for raw in pd.read_csv(prep.SOURCE, sep='\t', usecols=RAW_COLS,
                           dtype=str, chunksize=250000):
        valid = validate_raw(raw)
        qc['source_rows'] += len(raw)
        qc['invalid_rows'] += int((~valid).sum())
        for chrom, part in raw.loc[valid].groupby('CHROM'):
            c = int(chrom)
            lo, hi = part.GENPOS.astype(int).agg(['min', 'max'])
            prev = bounds.get(c, (int(lo), int(hi)))
            bounds[c] = (min(prev[0], int(lo)), max(prev[1], int(hi)))
            part.to_csv(root/f'raw/chr{c}.tsv', sep='\t', index=False,
                        mode='a' if c in seen else 'x', header=c not in seen)
            seen.add(c)
    ranges = pd.DataFrame([[c, a, b, f'native_hg38_chr{c}_sourceall']
                          for c, (a, b) in sorted(bounds.items())], columns=REGION_COLS)
    ranges.to_csv(root/'regions.tsv', sep='\t', index=False)
    ranges.to_csv(root/'harmonization_chromosome_ranges.tsv', sep='\t', index=False)
    (root/'qc/source.json').write_text(json.dumps(dict(source=str(prep.SOURCE),
        sha256=prep.SOURCE_SHA, counts=dict(qc)), indent=2)+'\n')


def clump_regions(clumps, data, chrom, flank=500000):
    """Use full clump spans (not disjoint windows around individual members)."""
    if data.rsid.duplicated().any():
        raise ValueError('Duplicate harmonized IDs')
    positions = data.set_index('rsid').position.to_dict()
    spans = []
    for row in clumps.itertuples(index=False):
        ids = [str(row.SNP)]
        if str(row.SP2) not in ('NONE', 'nan', ''):
            ids += [re.sub(r'\(\d+\)$', '', s) for s in str(row.SP2).split(',')]
        missing = set(ids)-positions.keys()
        if missing:
            raise ValueError(f'Clump IDs absent from harmonized source: {missing}')
        coords = [int(positions[s]) for s in ids]
        spans.append((max(1, min(coords)-flank), max(coords)+flank))
    merged = []
    for a, b in sorted(spans):
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return pd.DataFrame([[chrom, a, b, f'MCHclump_chr{chrom}_{a}_{b}']
                         for a, b in merged], columns=REGION_COLS)


def chromosome(root, chrom):
    prep.chromosome(root, chrom)
    whole = root/f'loci/native_hg38_chr{chrom}_sourceall/summary.raw.tsv'
    data = pd.read_csv(whole, sep='\t') if whole.exists() else pd.DataFrame(columns=prep.FIELDS)
    prefix = root/f'clumps/chr{chrom}'
    clumps = pd.DataFrame(columns=['SNP', 'SP2'])
    if len(data) and data.p.lt(5e-8).any():
        pd.DataFrame({'SNP': data.rsid, 'P': data.p.clip(lower=1e-300)}).to_csv(
            str(prefix)+'.assoc', sep='\t', index=False)
        data.rsid.to_csv(str(prefix)+'.extract', index=False, header=False)
        command = [PLINK, '--bfile', prep.LD_PATTERN.format(chrom=chrom),
                   '--extract', str(prefix)+'.extract', '--geno', '0.02',
                   '--clump', str(prefix)+'.assoc', '--clump-p1', '5e-8',
                   '--clump-p2', '0.01', '--clump-r2', '0.1', '--clump-kb', '1000',
                   '--threads', '4', '--memory', '32000', '--out', str(prefix)]
        subprocess.run(command, check=True)
        output = Path(str(prefix)+'.clumped')
        if output.exists():
            clumps = pd.read_csv(output, sep=r'\s+')
        elif 'No significant --clump results' not in Path(str(prefix)+'.log').read_text():
            raise RuntimeError('Missing clump output without explicit no-results message')
    regions = clump_regions(clumps, data, chrom)
    regions.to_csv(root/f'clumps/chr{chrom}.regions.tsv', sep='\t', index=False)
    manifest = []
    for r in regions.itertuples(index=False):
        part = data.loc[data.position.between(r.start, r.end)]
        loc = root/'loci'/r.locus_id
        loc.mkdir()
        part.to_csv(loc/'summary.raw.tsv', sep='\t', index=False)
        part.rsid.to_csv(loc/'variants.extract', index=False, header=False)
        lead = part.loc[part.p.idxmin()]
        manifest.append([len(manifest), 'MCH', r.locus_id, chrom, r.start, r.end,
                         lead.rsid, int(lead.position), lead.p,
                         -np.log10(max(lead.p, 1e-300)), len(part)])
    pd.DataFrame(manifest, columns=prep.MANIFEST).to_csv(
        root/f'manifests/chr{chrom}.tsv', sep='\t', index=False)
    (root/f'qc/clump_chr{chrom}.json').write_text(json.dumps(dict(
        harmonized_variants=len(data), clumps=len(clumps), regions=len(regions),
        zero_p_values=int(data.p.eq(0).sum()),
        p_underflow_policy='Clamp to 1e-300 for PLINK only; tied extreme P values remain tied',
        p1=5e-8, p2=.01, r2=.1, radius_kb=1000, padding_bp=500000,
        gctb_used_for_selection=False), indent=2)+'\n')


def dispatch(root):
    from launch_clump import sbatch
    submit_mch.sbatch = sbatch
    regions = pd.concat([pd.read_csv(root/f'clumps/chr{c}.regions.tsv', sep='\t')
                         for c in range(1, 23)], ignore_index=True)
    regions.to_csv(root/'regions.tsv', sep='\t', index=False)
    submit_mch.dispatch(root)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['select', 'chromosome', 'dispatch'])
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--chrom', type=int)
    args = parser.parse_args()
    if args.stage == 'select':
        split(args.root)
    elif args.stage == 'chromosome':
        chromosome(args.root, args.chrom)
    else:
        dispatch(args.root)
