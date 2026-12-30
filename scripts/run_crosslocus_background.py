#!/usr/bin/env python3
"""Checkpointed exact-motif cross-chromosome and LD-block sensitivity scoring."""
import argparse
import json
import os

import numpy as np
import pandas as pd

from crosslocus_background_common import (
    ROOT, V2, PARENT, SOURCE, PFMS, CELLS, TRAITS, KEYS, read, sha,
    save_json, signature, blocked_summary, primary_gate, sensitivity_gate,
)
from run_motif_perturbation_pilot import Intervals, load_pwms, score_batch, score_scalar


def main(trait, shard, limit):
    prepared = ROOT / 'prepared' / trait
    ready = json.loads((prepared / 'COMPLETE.json').read_text())
    for path, digest in ready['signature'].items():
        assert sha(path) == digest
    for name, digest in ready['outputs'].items():
        assert sha(prepared / name) == digest
    variants = read(prepared / 'variants.tsv.gz')
    sequences = np.load(prepared / 'sequences.npy')
    vi = {k: i for i, k in enumerate(variants.variant_key)}
    assert len(vi) == len(variants)
    controls = read(prepared / 'controls.tsv.gz')
    groups = {(m, s, int(gc)): np.array([vi[k] for k in g.variant_key], dtype=int)
              for (m, s, gc), g in controls.loc[controls.score_status.eq('scored')].groupby(['method', 'match_stratum', 'gc_bin'])}
    requests = read(prepared / 'requests.tsv.gz')
    requests['request_index'] = np.arange(len(requests))
    targets = read(prepared / 'targets.tsv.gz').set_index(['method', 'variant_key'])
    motifs = read(prepared / 'motifs.tsv')
    motifs = motifs.loc[motifs.shard.eq(shard), 'selected_motif_id'].tolist()
    if limit:
        motifs = motifs[:limit]
    pwms = load_pwms(PFMS, set(motifs))
    receipt = json.loads((PARENT / 'base/dnase_receipt.json').read_text())
    tracks = {c: Intervals([r['path'] for r in receipt['files'] if r['cell'] == c]) for c in CELLS}
    foodie = {c: Intervals([SOURCE / 'input' / f'{c}_NDR_Called_Footprints.bed']) for c in CELLS}
    old = read(V2 / 'results/site_background_v2.tsv.gz')
    old = old.loc[old.trait.eq(trait) & old.selected_motif_id.isin(motifs)].set_index(KEYS)
    sig = signature(__file__, [prepared / 'COMPLETE.json'])
    var_units = variants.unit_id.to_numpy()
    var_chrom = variants.chrom.to_numpy()
    var_pos = variants.pos0.to_numpy()
    other_pip = {m: pd.to_numeric(variants[c], errors='coerce').to_numpy()
                 for m, c in [('FINEMAP', 'gctb_PIP'), ('GCTB', 'finemap_pip')]}
    for motif in motifs:
        folder = ROOT / 'shards' / trait / motif
        checkpoint = folder / 'COMPLETE.json'
        if checkpoint.exists():
            record = json.loads(checkpoint.read_text())
            assert record['signature'] == sig
            for name, digest in record['outputs'].items():
                assert sha(folder / record['attempt'] / name) == digest
            continue
        out = folder / ('attempt_' + os.environ.get('SLURM_JOB_ID', 'local'))
        out.mkdir(parents=True, exist_ok=False)
        req = requests.loc[requests.selected_motif_id.eq(motif)]
        pools = {}
        needed = set(req.variant_key.map(vi))
        for row in req.itertuples():
            target = targets.loc[(row.method, row.variant_key)]
            pool = groups.get((row.method, target.match_stratum, int(target.gc_bin)), np.array([], dtype=int))
            pool = pool[variants[row.cell + '_SNP_DNase'].to_numpy()[pool]]
            pools[(row.method, row.variant_key, row.cell)] = pool
            needed.update(pool)
        ii = np.array(sorted(needed), dtype=int)
        values = np.vstack([score_batch(sequences[a].tolist(), variants.alt.iloc[a].tolist(), pwms[motif])
                            for a in np.array_split(ii, max(1, int(np.ceil(len(ii) / 10000))))])
        scalar_ids = sorted({0, len(ii) // 2, len(ii) - 1})
        for j in scalar_ids:
            np.testing.assert_allclose(values[j], score_scalar(str(sequences[ii[j]]), variants.alt.iloc[ii[j]], pwms[motif]), atol=1e-10, rtol=0)
        scores = np.full((len(variants), 6), np.nan)
        scores[ii] = values
        binding = np.maximum(scores[:, 0], scores[:, 1]) / pwms[motif].max(axis=1).sum()
        hits, fp_hits = {}, {}
        for cell in CELLS:
            hit = np.zeros(len(variants), dtype=bool)
            fp = np.zeros(len(variants), dtype=bool)
            for chrom, group in variants.iloc[ii].groupby('chrom'):
                ids = group.index.to_numpy()
                pos = group.pos0.to_numpy()
                hit[ids] = tracks[cell].contains(chrom, pos) & tracks[cell].contains(chrom, pos + scores[ids, 4])
                fp[ids] = foodie[cell].contains(chrom, pos) & foodie[cell].contains(chrom, pos + scores[ids, 4])
            hits[cell], fp_hits[cell] = hit, fp
        rows, unit_rows, chrom_rows, memberships = [], [], [], []
        for row in req.itertuples():
            key = tuple(getattr(row, c) for c in KEYS)
            before = old.loc[key]
            i = vi[row.variant_key]
            np.testing.assert_allclose(scores[i, 3], float(before.observed_modulation), atol=1e-10, rtol=0)
            np.testing.assert_allclose(binding[i], float(before.binding_fraction), atol=1e-10, rtol=0)
            assert bool(hits[row.cell][i]) == before.target_in_DNase
            assert fp_hits[row.cell][i], ('candidate_not_FOODIE_joint', key)
            pool = pools[(row.method, row.variant_key, row.cell)]
            bound = pool[np.abs(binding[pool] - binding[i]) <= .1 + 1e-12]
            accessible = bound[hits[row.cell][bound]]
            other_units = accessible[(var_units[accessible] != var_units[i]) & (accessible != i)]
            cross = other_units[var_chrom[other_units] != var_chrom[i]]
            applies = bool(hits[row.cell][i])
            if not applies:
                other_units = np.array([], dtype=int)
                cross = np.array([], dtype=int)
            assert i not in cross and (var_chrom[cross] != var_chrom[i]).all()
            assert (var_units[cross] != var_units[i]).all()
            subset_fp = cross[fp_hits[row.cell][cross]]
            subset_other = cross[~(other_pip[row.method][cross] >= .1)]
            observed = abs(scores[i, 3])
            seed = '|'.join(key)
            stats, u, c = blocked_summary(observed, np.abs(scores[cross, 3]), var_units[cross], var_chrom[cross], seed)
            expanded, _, _ = blocked_summary(observed, np.abs(scores[other_units, 3]), var_units[other_units], var_chrom[other_units], seed + '|other_units', bootstrap=False)
            fp_stats, _, _ = blocked_summary(observed, np.abs(scores[subset_fp, 3]), var_units[subset_fp], var_chrom[subset_fp], seed + '|foodie', bootstrap=False)
            low_stats, _, _ = blocked_summary(observed, np.abs(scores[subset_other, 3]), var_units[subset_other], var_chrom[subset_other], seed + '|other_low', bootstrap=False)
            for frame, bucket in [(u, unit_rows), (c, chrom_rows)]:
                frame['request_index'] = row.request_index
                bucket.append(frame)
            if len(other_units):
                memberships.append(pd.DataFrame(dict(request_index=row.request_index,
                    control_variant_key=variants.variant_key.iloc[other_units].to_numpy(),
                    in_primary=var_chrom[other_units] != var_chrom[i],
                    foodie_joint=fp_hits[row.cell][other_units],
                    other_method_high_pip=other_pip[row.method][other_units] >= .1)))
            covariance = {}
            for field, values_all in [('maf', variants.maf.to_numpy()), ('gc_fraction', variants.gc_fraction.to_numpy()), ('binding', binding)]:
                diff = np.abs(values_all[cross] - values_all[i])
                covariance[field + '_abs_difference_mean'] = float(diff.mean()) if len(diff) else np.nan
                covariance[field + '_abs_difference_max'] = float(diff.max()) if len(diff) else np.nan
            rows.append(dict(zip(KEYS, key), request_index=row.request_index,
                observed_modulation=scores[i, 3], binding_fraction=binding[i],
                target_joint_DNase=applies, target_unit=var_units[i], target_chrom=var_chrom[i],
                n_stratum_gc_accessible_snp=len(pool), n_binding=len(bound), n_joint_accessible=len(accessible),
                primary_status=stats['coverage'] if applies else 'target_not_joint_DNase',
                **{'primary_' + k: v for k, v in stats.items()},
                **{'other_units_' + k: v for k, v in expanded.items()},
                **{'foodie_' + k: v for k, v in fp_stats.items()},
                **{'otherlow_' + k: v for k, v in low_stats.items()}, **covariance,
                cross_primary_support=applies and primary_gate(stats),
                cross_sensitivity_support=sensitivity_gate(fp_stats) and sensitivity_gate(low_stats),
                local_n_controls=int(before.n_controls), local_tail_rank=before.empirical_tail_rank,
                local_background_status=before.background_status,
                local_comparison='local_unresolved' if before.n_controls < 20 else 'limited_local_comparison',
                inference_claim='descriptive_cluster_aware_not_significance_or_causality'))
        pd.DataFrame(rows).to_csv(out / 'site_background_v3.tsv.gz', sep='\t', index=False)
        pd.concat(unit_rows, ignore_index=True).to_csv(out / 'unit_contributions.tsv.gz', sep='\t', index=False)
        pd.concat(chrom_rows, ignore_index=True).to_csv(out / 'chromosome_contributions.tsv.gz', sep='\t', index=False)
        membership = pd.concat(memberships, ignore_index=True) if memberships else pd.DataFrame(columns=['request_index', 'control_variant_key', 'in_primary', 'foodie_joint', 'other_method_high_pip'])
        membership.to_csv(out / 'matched_control_membership.tsv.gz', sep='\t', index=False)
        audit = variants.iloc[ii][['variant_key', 'chrom', 'pos0', 'unit_id', 'match_stratum', 'gc_bin']].reset_index(drop=True)
        for j, name in enumerate(['ref_score', 'alt_score', 'delta_alt_ref', 'modulation', 'center_offset', 'reverse_strand']):
            audit[name] = values[:, j]
        audit['binding_fraction'] = binding[ii]
        for cell in CELLS:
            audit[cell + '_joint_DNase'] = hits[cell][ii]
            audit[cell + '_joint_FOODIE'] = fp_hits[cell][ii]
        audit.to_csv(out / 'scored_pool.tsv.gz', sep='\t', index=False)
        save_json(checkpoint, dict(trait=trait, motif=motif, rows=len(rows), scored_variants=len(ii),
            scalar_checks=len(scalar_ids), old_site_checks=len(rows), signature=sig, attempt=out.name,
            outputs={p.name: sha(p) for p in out.iterdir()}))
        print(trait, motif, len(rows), 'sites', len(ii), 'scored', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trait', choices=TRAITS, required=True)
    p.add_argument('--shard', type=int, required=True)
    p.add_argument('--limit', type=int, default=0)
    a = p.parse_args()
    assert 0 <= a.shard < 32
    main(a.trait, a.shard, a.limit)
