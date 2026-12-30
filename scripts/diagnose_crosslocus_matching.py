#!/usr/bin/env python3
"""Read saved scores to diagnose caliper coverage; never recompute inference."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_motif_perturbation_pilot import Intervals


BASE = Path('/__vartfbridge__/work/varTFBridge')
ROOT = BASE / 'foodie_crosslocus_background_20261021'
KEYS = ['trait', 'method', 'cell', 'variant_key', 'selected_motif_id']
CALIPERS = [.05, .1, .15, .2, float('inf')]


def read(path):
    return pd.read_csv(path, sep='\t')


def union(intervals):
    result = []
    for start, end in sorted(intervals):
        if result and start <= result[-1][1]:
            result[-1][1] = max(end, result[-1][1])
        else:
            result.append([int(start), int(end)])
    return result


def overlap(a, b):
    i = j = total = 0
    while i < len(a) and j < len(b):
        total += max(0, min(a[i][1], b[j][1]) - max(a[i][0], b[j][0]))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return total


def main(trait, output):
    output.mkdir(parents=True, exist_ok=False)
    prep = ROOT / 'prepared' / trait
    variants = read(prep / 'variants.tsv.gz').set_index('variant_key')
    controls = read(prep / 'controls.tsv.gz')
    groups = {key: set(g.variant_key) for key, g in controls.groupby(
        ['method', 'match_stratum', 'gc_bin'])}
    sites = read(ROOT / 'results/site_background_v3.tsv.gz')
    sites = sites.loc[sites.trait.eq(trait)].copy()
    p1 = read(ROOT / 'results/summary/P1_chain_local_cross_comparison.tsv')
    p1keys = set(zip(p1.cell, p1.variant_key, p1.selected_motif_id))
    rows = []
    checked = 0
    for motif, group in sites.groupby('selected_motif_id'):
        folder = ROOT / 'shards' / trait / motif
        receipt = json.loads((folder / 'COMPLETE.json').read_text())
        scores = read(folder / receipt['attempt'] / 'scored_pool.tsv.gz')
        for r in group.itertuples():
            t = variants.loc[r.variant_key]
            keys = groups.get((r.method, t.match_stratum, int(t.gc_bin)), set())
            pool = scores.loc[scores.variant_key.isin(keys)]
            pool = pool.loc[variants.loc[pool.variant_key, r.cell + '_SNP_DNase'].to_numpy()]
            assert len(pool) == r.n_stratum_gc_accessible_snp
            joint = pool.loc[pool[r.cell + '_joint_DNase']]
            cross = joint.loc[joint.chrom.ne(r.target_chrom) & joint.unit_id.ne(r.target_unit)
                             & joint.variant_key.ne(r.variant_key)]
            if not r.target_joint_DNase:
                cross = cross.iloc[:0]
            diff = abs(cross.binding_fraction - r.binding_fraction)
            for caliper in CALIPERS:
                selected = cross.loc[diff.le(caliper + 1e-12)]
                n = len(selected)
                units, chromosomes = selected.unit_id.nunique(), selected.chrom.nunique()
                if caliper == .1:
                    assert (n, units, chromosomes) == (r.primary_n_controls, r.primary_n_units, r.primary_n_chromosomes)
                    checked += 1
                rows.append({**{k: getattr(r, k) for k in KEYS},
                    'p1': (r.cell, r.variant_key, motif) in p1keys,
                    'rsid': t.rsid, 'applicable': r.target_joint_DNase,
                    'binding_fraction': r.binding_fraction,
                    'caliper': str(caliper), 'n_controls': n, 'n_units': units,
                    'n_chromosomes': chromosomes, 'adequate': n >= 100 and units >= 20 and chromosomes >= 10,
                    'pool_before_binding': len(pool), 'joint_before_binding': len(joint),
                    'cross_before_binding': len(cross),
                    'mean_binding_difference': float(diff.loc[selected.index].mean()) if n else None})
    d = pd.DataFrame(rows)
    d.to_csv(output / 'coverage_only.tsv.gz', sep='\t', index=False)
    summaries = []
    for label, subset in [('all', d), ('P1', d.loc[d.p1])]:
        for caliper, g in subset.groupby('caliper'):
            applicable = g.loc[g.applicable]
            summaries.append(dict(trait=trait, group=label, caliper=caliper, records=len(g),
                applicable=len(applicable), no_controls=int(applicable.n_controls.eq(0).sum()),
                adequate=int(g.adequate.sum()), at_least_20=int(g.n_controls.ge(20).sum()),
                median_controls=float(applicable.n_controls.median()), max_controls=int(g.n_controls.max()),
                sum_memberships=int(g.n_controls.sum())))
    pd.DataFrame(summaries).to_csv(output / 'summary.tsv', sep='\t', index=False)
    # An upper-bound spatial universe, not a count of eligible control SNPs.
    membership = read(prep / 'ld_unit_membership.tsv')
    regions = {'chr' + str(c): union(zip(g.original_start, g.original_end))
               for c, g in membership.groupby('chrom')}
    receipt = json.loads((BASE / 'foodie_eregulon_calibration_20261021/base/dnase_receipt.json').read_text())
    geometry = []
    for cell in ['K562', 'GM12878', 'HepG2']:
        for name, paths in [('DNase', [r['path'] for r in receipt['files'] if r['cell'] == cell]),
                            ('FOODIE', [BASE / 'foodie_three_cell_20261020/input' / (cell + '_NDR_Called_Footprints.bed')])]:
            track = Intervals(paths)
            total = inside = 0
            for c in range(1, 23):
                chrom = 'chr' + str(c)
                intervals = track.data.get(chrom, [])
                total += sum(end - start for start, end in intervals)
                inside += overlap(intervals, regions.get(chrom, []))
            geometry.append(dict(trait=trait, cell=cell, track=name, autosomal_bp=int(total),
                in_mapped_regions_bp=int(inside), outside_fraction=1 - inside / total,
                total_to_inside_ratio=total / inside))
    pd.DataFrame(geometry).to_csv(output / 'spatial_coverage.tsv', sep='\t', index=False)
    (output / 'COMPLETE.json').write_text(json.dumps(dict(trait=trait, exact_default_checks=checked,
        mode='coverage_diagnostic_only_no_pvalues_no_reranking', calipers=[str(x) for x in CALIPERS]), indent=2))
    print(pd.DataFrame(summaries).to_string(index=False), flush=True)
    print(pd.DataFrame(geometry).to_string(index=False), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--trait', choices=['MCH', 'MCV', 'RBCDW'], required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    main(args.trait, args.output)
