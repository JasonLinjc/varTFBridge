#!/usr/bin/env python3
"""Coverage-first motif matching across the expanded genome-wide SNP universe."""
import argparse
import json
import subprocess

import numpy as np
import pandas as pd

from genomewide_background_common import (
    ROOT, OLD, TRAITS, CELLS, PFMS, KEYS, read, sha, start, finish, tracks,
)
from run_motif_perturbation_pilot import load_pwms, score_batch, score_scalar


def counts(indices, variants, own_status, own_pip, other_high):
    d = variants.iloc[indices]
    n, u, c = len(d), d.unit_id.nunique(), d.chrom.nunique()
    n2 = d.unit_r2_02.nunique()
    status, pip = own_status[indices], own_pip[indices]
    return dict(n_controls=n, n_units=u, n_chromosomes=c, n_units_r2_02=n2,
        adequate=n >= 100 and u >= 20 and c >= 10,
        known_qc_passed=int((status == 'observed_qc_passed').sum()),
        unknown_pip=int((status == 'not_assessed_or_unmatched').sum()),
        unavailable_or_qc_failed=int((~np.isin(status, ['observed_qc_passed', 'not_assessed_or_unmatched'])).sum()),
        known_low_pip=int(((status == 'observed_qc_passed') & (pip < .01)).sum()),
        raw_high_pip_either_method=int(other_high[indices].sum()),
        max_unit_share=float(d.unit_id.value_counts().max() / n) if n else np.nan)


def main(shard, limit):
    subprocess.run(['sha256sum', '--check', str(ROOT / 'downstream.sha256')], check=True)
    parts, seqs, upstream = [], [], {}
    for chrom in range(1, 23):
        prep, ld = ROOT / 'prepared' / f'chr{chrom}', ROOT / 'ld' / f'chr{chrom}'
        for folder, names in [(prep, ['variants.tsv.gz', 'sequences.npy']), (ld, ['variant_units.tsv.gz'])]:
            receipt = json.loads((folder / 'COMPLETE.json').read_text())
            for name in names:
                assert sha(folder / name) == receipt['outputs'][name]
            upstream[str(folder / 'COMPLETE.json')] = sha(folder / 'COMPLETE.json')
        v = read(prep / 'variants.tsv.gz')
        units = read(ld / 'variant_units.tsv.gz').set_index('variant_key')
        v['unit_id'] = v.variant_key.map(units['unit_r2_0.1'])
        v['unit_r2_02'] = v.variant_key.map(units['unit_r2_0.2'])
        assert v.unit_id.notna().all()
        parts.append(v)
        seqs.append(np.load(prep / 'sequences.npy'))
    variants = pd.concat(parts, ignore_index=True)
    sequences = np.concatenate(seqs)
    assert variants.variant_key.is_unique and len(variants) == len(sequences)
    vi = {key: i for i, key in enumerate(variants.variant_key)}
    groups, annotation, targets = {}, {}, {}
    for trait in TRAITS:
        folder = ROOT / 'annotations' / trait
        receipt = json.loads((folder / 'COMPLETE.json').read_text())
        assert sha(folder / 'annotated_gwas.tsv.gz') == receipt['outputs']['annotated_gwas.tsv.gz']
        upstream[str(folder / 'COMPLETE.json')] = sha(folder / 'COMPLETE.json')
        d = read(folder / 'annotated_gwas.tsv.gz')
        old_targets = read(OLD / 'prepared' / trait / 'targets.tsv.gz').drop_duplicates('variant_key')
        target_meta = d.set_index('variant_key').loc[old_targets.variant_key]
        np.testing.assert_array_equal(target_meta.match_stratum.to_numpy(), old_targets.match_stratum.to_numpy())
        d['global_i'] = d.variant_key.map(vi)
        assert d.global_i.notna().all()
        d['gc_bin'] = variants.gc_bin.to_numpy()[d.global_i]
        for (match, gc), g in d.groupby(['match_stratum', 'gc_bin']):
            groups[(trait, match, int(gc))] = g.global_i.to_numpy(dtype=int)
        targets[trait] = d.set_index('variant_key')
        a = {}
        for col in ['finemap_pip', 'gctb_PIP']:
            a[col] = np.full(len(variants), np.nan)
            a[col][d.global_i] = d[col].to_numpy()
        for col in ['finemap_pip_status', 'gctb_pip_status']:
            a[col] = np.full(len(variants), 'no_trait_QC', dtype=object)
            a[col][d.global_i] = d[col].to_numpy()
        for col in ['known_raw_high_pip', 'inside_selected_region']:
            a[col] = np.zeros(len(variants), dtype=bool)
            a[col][d.global_i] = d[col].to_numpy()
        annotation[trait] = a
    old = read(OLD / 'results/site_background_v3.tsv.gz')
    motifs = sorted(old.selected_motif_id.unique())[shard::64]
    if limit:
        motifs = motifs[:limit]
    dnase, fp = tracks()
    pwms = load_pwms(PFMS, set(motifs)) if motifs else {}
    for motif in motifs:
        out = ROOT / 'scores' / motif
        if not start(out):
            continue
        req = old.loc[old.selected_motif_id.eq(motif)]
        pools, needed = {}, set(req.variant_key.map(vi))
        for r in req.itertuples():
            t = targets[r.trait].loc[r.variant_key]
            i = vi[r.variant_key]
            pool = groups.get((r.trait, t.match_stratum, int(variants.gc_bin.iloc[i])), np.array([], dtype=int))
            pool = pool[variants[r.cell + '_SNP_DNase'].to_numpy()[pool]]
            pools[(r.trait, r.cell, r.variant_key)] = pool
            needed.update(pool)
        ids = np.array(sorted(needed), dtype=int)
        values = np.vstack([score_batch(sequences[p].tolist(), variants.alt.iloc[p].tolist(), pwms[motif])
                            for p in np.array_split(ids, max(1, int(np.ceil(len(ids) / 5000))))])
        scalar_ids = sorted({0, len(ids) // 2, len(ids) - 1})
        for j in scalar_ids:
            np.testing.assert_allclose(values[j], score_scalar(str(sequences[ids[j]]), variants.alt.iloc[ids[j]], pwms[motif]), atol=1e-10, rtol=0)
        scores = np.full((len(variants), 6), np.nan)
        scores[ids] = values
        binding = np.maximum(scores[:, 0], scores[:, 1]) / pwms[motif].max(axis=1).sum()
        hit, food = {}, {}
        for cell in CELLS:
            hit[cell], food[cell] = np.zeros(len(variants), dtype=bool), np.zeros(len(variants), dtype=bool)
            for chrom, g in variants.iloc[ids].groupby('chrom'):
                ii, pos = g.index.to_numpy(), g.pos0.to_numpy()
                hit[cell][ii] = dnase[cell].contains(chrom, pos) & dnase[cell].contains(chrom, pos + scores[ii, 4])
                food[cell][ii] = fp[cell].contains(chrom, pos) & fp[cell].contains(chrom, pos + scores[ii, 4])
        rows, members = [], []
        for r in req.itertuples():
            key = {k: getattr(r, k) for k in KEYS}
            i = vi[r.variant_key]
            np.testing.assert_allclose(scores[i, 3], r.observed_modulation, atol=1e-10, rtol=0)
            np.testing.assert_allclose(binding[i], r.binding_fraction, atol=1e-10, rtol=0)
            assert hit[r.cell][i] == r.target_joint_DNase
            pool = pools[(r.trait, r.cell, r.variant_key)]
            eligible = pool[hit[r.cell][pool] & variants.chrom.iloc[pool].ne(variants.chrom.iloc[i]).to_numpy()
                            & variants.unit_id.iloc[pool].ne(variants.unit_id.iloc[i]).to_numpy()]
            if not hit[r.cell][i]:
                eligible = np.array([], dtype=int)
            a = annotation[r.trait]
            prefix, pip_col = ('finemap', 'finemap_pip') if r.method == 'FINEMAP' else ('gctb', 'gctb_PIP')
            status, pip = a[prefix + '_pip_status'], a[pip_col]
            primary = eligible[np.abs(binding[eligible] - binding[i]) <= .1 + 1e-12]
            subsets = [('genomewide', str(c), eligible[np.abs(binding[eligible] - binding[i]) <= c + 1e-12])
                       for c in [.05, .1, .15, .2, float('inf')]]
            subsets += [
                ('exclude_known_high_pip', '0.1', primary[~a['known_raw_high_pip'][primary]]),
                ('outside_selected_regions', '0.1', primary[~a['inside_selected_region'][primary]]),
                ('known_low_pip', '0.1', primary[(status[primary] == 'observed_qc_passed') & (pip[primary] < .01)]),
                ('unknown_pip', '0.1', primary[status[primary] == 'not_assessed_or_unmatched']),
                ('foodie_joint', '0.1', primary[food[r.cell][primary]]),
            ]
            for label, caliper, subset in subsets:
                assert i not in subset
                stats = counts(subset, variants, status, pip, a['known_raw_high_pip'])
                rows.append(dict(**key, background=label, caliper=caliper,
                    target_joint_DNase=bool(hit[r.cell][i]), target_binding=float(binding[i]),
                    before_binding=len(eligible), **stats,
                    mean_binding_difference=float(np.abs(binding[subset] - binding[i]).mean()) if len(subset) else np.nan,
                    old_v3_n_controls=r.primary_n_controls, old_v3_n_units=r.primary_n_units,
                    old_v3_n_chromosomes=r.primary_n_chromosomes,
                    interpretation='coverage_only_not_inference_or_promotion'))
            if len(primary):
                members.append(pd.DataFrame(dict(**{k: [v] * len(primary) for k, v in key.items()},
                    control_variant_key=variants.variant_key.iloc[primary].to_numpy(),
                    unit_id=variants.unit_id.iloc[primary].to_numpy(), own_pip=pip[primary],
                    own_pip_status=status[primary], known_high_pip=a['known_raw_high_pip'][primary],
                    inside_selected_region=a['inside_selected_region'][primary])))
        pd.DataFrame(rows).to_csv(out / 'coverage.tsv.gz', sep='\t', index=False)
        membership = pd.concat(members, ignore_index=True) if members else pd.DataFrame(columns=KEYS + ['control_variant_key', 'unit_id', 'own_pip', 'own_pip_status', 'known_high_pip', 'inside_selected_region'])
        membership.to_csv(out / 'primary_membership.tsv.gz', sep='\t', index=False)
        audit = variants.iloc[ids][['variant_key', 'chrom', 'pos0', 'unit_id', 'gc_bin']].copy()
        audit['binding_fraction'], audit['modulation'] = binding[ids], scores[ids, 3]
        audit.to_csv(out / 'scored_pool.tsv.gz', sep='\t', index=False)
        finish(out, motif=motif, exact_target_checks=len(req), scalar_checks=len(scalar_ids),
               scored_variants=len(ids), upstream_checkpoints=upstream)
        print('SCORED', motif, len(req), len(ids), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--shard', type=int, required=True, choices=range(64))
    p.add_argument('--limit', type=int, default=0)
    a = p.parse_args()
    main(a.shard, a.limit)
