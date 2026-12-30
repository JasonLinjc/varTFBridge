#!/usr/bin/env python3
"""Read-only signal-anchored long-range LD screen; not a partitioning proof."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from make_ld import decode

LOCUS = 'MCHclump_chr6_23495329_38346725'
PREFIX = '/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr6_GEL'


def crosses(positions, anchor_position, boundary):
    return (positions > boundary) if anchor_position <= boundary else (positions <= boundary)


def audit(root, out):
    out.mkdir(parents=True, exist_ok=False)
    source = root/'loci'/LOCUS/'summary.raw.tsv'
    data = pd.read_csv(source, sep='\t').sort_values('position').reset_index(drop=True)
    if data.rsid.duplicated().any():
        raise ValueError('Nonunique variant IDs')
    clumps = pd.read_csv(root/'clumps/chr6.clumped', sep=r'\s+')
    anchors = set(clumps.loc[clumps.SNP.isin(data.rsid), 'SNP'])
    # Add a systematic screen across weakly associated stretches as well.
    for _, part in data.groupby(data.position//100000):
        anchors.add(part.loc[part.z.abs().idxmax(), 'rsid'])
        anchors.add(part.loc[part.maf.idxmax(), 'rsid'])
    fam = [line.split() for line in Path(PREFIX+'.fam').open()]
    if any(row[2:4] != ['0', '0'] for row in fam):
        raise ValueError('Expected unrelated founders')
    n = len(fam)
    wanted = set(data.rsid)
    selected = []
    for i, line in enumerate(Path(PREFIX+'.bim').open()):
        fields = line.split()
        if fields[1] in wanted:
            selected.append((i, fields[1]))
    if len(selected) != len(wanted) or len(set(s for _, s in selected)) != len(wanted):
        raise ValueError('Missing or duplicate BIM records')
    matrix = np.empty((len(data), n), dtype=np.float64)
    ids, freqs = [], []
    width = (n+3)//4
    with Path(PREFIX+'.bed').open('rb') as handle:
        if handle.read(3) != b'\x6c\x1b\x01':
            raise ValueError('Not variant-major BED')
        for index, snp in selected:
            handle.seek(3+index*width)
            block = handle.read(width)
            if len(block) != width:
                raise ValueError('Truncated BED')
            x = decode(block, n)
            missing = np.isnan(x)
            if missing.mean() > .02 or missing.all():
                continue
            mean = np.nanmean(x)
            x -= mean
            x[missing] = 0
            norm = np.linalg.norm(x)
            if norm == 0:
                continue
            matrix[len(ids)] = x/norm
            ids.append(snp)
            freqs.append(mean/2)
    matrix = matrix[:len(ids)]
    data = data.set_index('rsid').loc[ids].reset_index()
    if np.max(np.abs(data.effect_allele_frequency.to_numpy()-freqs)) > .1001:
        raise ValueError('Actual LD/source allele frequencies disagree')
    positions = data.position.to_numpy()
    anchor_indices = [i for i, snp in enumerate(ids) if snp in anchors]
    data.iloc[anchor_indices].to_csv(out/'anchors.tsv', sep='\t', index=False)
    boundaries = np.arange(24000000, 38000001, 250000)
    maximum = np.zeros(len(boundaries))
    counts = np.zeros((len(boundaries), 3), dtype=np.int64)
    print(f'Loaded {len(ids)} variants, {n} individuals, {len(anchor_indices)} anchors', flush=True)
    with (out/'long_range_anchor_links.tsv').open('w') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['anchor', 'anchor_position', 'partner', 'partner_position', 'r2'])
        for start in range(0, len(anchor_indices), 16):
            subset = anchor_indices[start:start+16]
            ld = matrix[subset] @ matrix.T
            if np.max(np.abs(ld)) > 1+1e-10:
                raise ValueError('Correlation exceeds roundoff tolerance')
            r2 = np.clip(ld, -1, 1)**2
            for j, i in enumerate(subset):
                for k, boundary in enumerate(boundaries):
                    values = r2[j, crosses(positions, positions[i], boundary)]
                    if len(values):
                        maximum[k] = max(maximum[k], float(values.max()))
                        for t, threshold in enumerate([.01, .05, .1]):
                            counts[k, t] += int((values >= threshold).sum())
                partners = np.flatnonzero((r2[j] >= .1) & (np.abs(positions-positions[i]) >= 250000))
                for other in partners:
                    writer.writerow([ids[i], positions[i], ids[other], positions[other], r2[j, other]])
            print(f'Anchors screened {min(start+16, len(anchor_indices))}/{len(anchor_indices)}', flush=True)
    result = pd.DataFrame({'boundary_hg38': boundaries,
        'left_variants': [(positions <= b).sum() for b in boundaries],
        'right_variants': [(positions > b).sum() for b in boundaries],
        'maximum_anchor_cross_r2': maximum,
        'anchor_cross_pairs_r2_ge_001': counts[:, 0],
        'anchor_cross_pairs_r2_ge_005': counts[:, 1],
        'anchor_cross_pairs_r2_ge_010': counts[:, 2]})
    result.to_csv(out/'boundary_screen.tsv', sep='\t', index=False)
    report = dict(source=str(source), source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        reference=PREFIX, individuals=n, regional_variants_before_ld_qc=len(wanted),
        regional_variants_after_ld_qc=len(ids), anchors=len(anchor_indices),
        missing_anchors=sorted(anchors-set(ids)),
        status='SCREEN_COMPLETE_REQUIRES_BOUNDARY_REVIEW',
        interpretation='All clump leads plus strongest |Z| and highest GWAS MAF variant per 100kb bin versus ALL eligible regional variants. Oriented anchor-pair counts may count a pair twice. No participant genotypes saved. This is not all-pairs LD; weak anchor-cross LD does not certify independence. Validate proposed boundaries with additional all-pairs boundary checks and expanded-window fits before partitioning. No automatic locus split or fine-mapping submission.')
    (out/'summary.json').write_text(json.dumps(report, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    audit(args.root, args.out)
