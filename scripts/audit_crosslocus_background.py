#!/usr/bin/env python3
"""Independent control-set and chromosome-statistic reconstruction on fixed records."""
import hashlib
import json
import numpy as np
import pandas as pd

from crosslocus_background_common import ROOT, V2, PARENT, SOURCE, TRAITS, CELLS, KEYS, PFMS, read, sha, save_json
from run_motif_perturbation_pilot import Intervals, load_pwms, score_scalar


def independent_statistics(observed, keys, scores, metadata, seed):
    if not keys:
        return {'n_controls': 0, 'n_units': 0, 'n_chromosomes': 0}
    chromosome_units = {}
    unit_values = {}
    for key in keys:
        row = metadata.loc[key]
        unit_values.setdefault((row.chrom, row.unit_id), []).append(abs(scores.loc[key, 'modulation']))
    for (chrom, unit), values in unit_values.items():
        vals = np.asarray(values)
        chromosome_units.setdefault(chrom, []).append((np.mean(vals >= observed - 1e-12), vals.mean()))
    means = np.array([np.mean(chromosome_units[c], axis=0) for c in sorted(chromosome_units)])
    n = len(means)
    pooled = np.array([abs(scores.loc[k, 'modulation']) for k in keys])
    result = dict(n_controls=len(keys), n_units=len(unit_values), n_chromosomes=n,
        balanced_tail_fraction=float(means[:, 0].mean()), balanced_background_mean=float(means[:, 1].mean()),
        smoothed_chrom_tail=float((1 + means[:, 0].sum()) / (n + 1)),
        pooled_tail_rank=float((1 + (pooled >= observed - 1e-12).sum()) / (len(keys) + 1)))
    if n > 1:
        leave = np.array([np.delete(means, i, axis=0).mean(axis=0) for i in range(n)])
        result['leave_chrom_tail_max'] = float(leave[:, 0].max())
        result['leave_chrom_excess_min'] = float(observed - leave[:, 1].max())
    if n >= 5:
        number = int(hashlib.sha256(('foodie-crosslocus-v3:' + seed).encode()).hexdigest()[:16], 16)
        indices = np.random.default_rng(number).integers(0, n, size=(1999, n))
        draws = means[indices].mean(axis=1)
        tails = np.quantile(draws[:, 0], [.025, .975])
        expectations = np.quantile(draws[:, 1], [.025, .975])
        result.update(bootstrap_tail_low=float(tails[0]), bootstrap_tail_high=float(tails[1]),
            bootstrap_mean_low=float(expectations[0]), bootstrap_mean_high=float(expectations[1]))
    return result


def main():
    site = read(ROOT / 'results/site_background_v3.tsv.gz')
    chain = read(V2 / 'results/chain_evidence_v2_by_trait_method.tsv.gz')
    examples = chain.loc[chain.rsid.eq('rs144204502') & chain.cell.eq('K562') & chain.human_tf_symbols.eq('E2F8'), KEYS].drop_duplicates()
    track_receipt = json.loads((PARENT / 'base/dnase_receipt.json').read_text())
    tracks = {c: Intervals([r['path'] for r in track_receipt['files'] if r['cell'] == c]) for c in CELLS}
    foodie = {c: Intervals([SOURCE / 'input' / f'{c}_NDR_Called_Footprints.bed']) for c in CELLS}
    audits, evaluations = [], 0
    for trait in TRAITS:
        prepared = ROOT / 'prepared' / trait
        manifest = json.loads((prepared / 'input_manifest.json').read_text())
        for path, digest in manifest.items():
            assert sha(path) == digest, path
        d = site.loc[site.trait.eq(trait)].sort_values(['primary_n_controls'] + KEYS)
        chosen = d.iloc[sorted({0, len(d) // 2, len(d) - 1})]
        selected = d.merge(examples, on=KEYS, validate='one_to_one')
        rows = pd.concat([chosen, selected]).drop_duplicates(KEYS)
        variants = read(prepared / 'variants.tsv.gz').set_index('variant_key')
        vi = {k: i for i, k in enumerate(variants.index)}
        sequences = np.load(prepared / 'sequences.npy')
        controls = read(prepared / 'controls.tsv.gz')
        targets = read(prepared / 'targets.tsv.gz').set_index(['method', 'variant_key'])
        pwms = load_pwms(PFMS, set(rows.selected_motif_id))
        for row in rows.itertuples():
            folder = ROOT / 'shards' / trait / row.selected_motif_id
            record = json.loads((folder / 'COMPLETE.json').read_text())
            scores = read(folder / record['attempt'] / 'scored_pool.tsv.gz').set_index('variant_key')
            members = read(folder / record['attempt'] / 'matched_control_membership.tsv.gz')
            target = targets.loc[(row.method, row.variant_key)]
            t = variants.loc[row.variant_key]
            pool = controls.loc[controls.method.eq(row.method) & controls.match_stratum.eq(target.match_stratum)
                & controls.gc_bin.eq(int(target.gc_bin)) & controls.score_status.eq('scored')]
            pool_keys = pool.variant_key.tolist()
            def joint(track, key):
                v = variants.loc[key]
                return bool(track.contains(v.chrom, np.array([v.pos0, v.pos0 + scores.loc[key, 'center_offset']])).all())
            accessible_snp = [k for k in pool_keys if tracks[row.cell].contains(variants.loc[k, 'chrom'], np.array([variants.loc[k, 'pos0']]))[0]]
            assert set(accessible_snp) <= set(scores.index)
            bound = [k for k in accessible_snp if abs(scores.loc[k, 'binding_fraction'] - row.binding_fraction) <= .1 + 1e-12]
            accessible = [k for k in bound if joint(tracks[row.cell], k)]
            assert len(accessible_snp) == row.n_stratum_gc_accessible_snp
            assert len(bound) == row.n_binding and len(accessible) == row.n_joint_accessible
            applies = joint(tracks[row.cell], row.variant_key)
            assert applies == row.target_joint_DNase
            expanded = [k for k in accessible if variants.loc[k, 'unit_id'] != t.unit_id and k != row.variant_key] if applies else []
            primary = [k for k in expanded if variants.loc[k, 'chrom'] != t.chrom]
            fp = [k for k in primary if joint(foodie[row.cell], k)]
            othercol = 'gctb_PIP' if row.method == 'FINEMAP' else 'finemap_pip'
            otherpip = pd.to_numeric(variants[othercol], errors='coerce')
            low = [k for k in primary if not otherpip.loc[k] >= .1]
            saved_members = members.loc[members.request_index.eq(row.request_index)]
            assert set(saved_members.control_variant_key) == set(expanded)
            assert set(saved_members.loc[saved_members.in_primary.eq(True), 'control_variant_key']) == set(primary)
            scalar_keys = {row.variant_key}
            # Fixed controls across the entire eligible pool plus every primary matched control.
            if accessible_snp:
                ordered = sorted(accessible_snp)
                scalar_keys.update(ordered[i] for i in sorted({0, len(ordered) // 2, len(ordered) - 1}))
            scalar_keys.update(primary)
            for key in sorted(scalar_keys):
                expected = score_scalar(str(sequences[vi[key]]), variants.loc[key, 'alt'], pwms[row.selected_motif_id])
                np.testing.assert_allclose(expected, scores.loc[key, ['ref_score', 'alt_score', 'delta_alt_ref', 'modulation', 'center_offset', 'reverse_strand']].to_numpy(dtype=float), atol=1e-10, rtol=0)
                evaluations += 1
            seed = '|'.join(str(getattr(row, k)) for k in KEYS)
            observed = abs(row.observed_modulation)
            for prefix, keys in [('primary', primary), ('other_units', expanded), ('foodie', fp), ('otherlow', low)]:
                result = independent_statistics(observed, keys, scores, variants, seed)
                for metric, value in result.items():
                    if prefix != 'primary' and metric.startswith('bootstrap'):
                        continue
                    np.testing.assert_allclose(value, float(getattr(row, prefix + '_' + metric)), atol=1e-10, rtol=0)
            audits.append(dict(trait=trait, method=row.method, cell=row.cell, variant_key=row.variant_key,
                motif=row.selected_motif_id, primary_controls=len(primary), scalar_evaluations=len(scalar_keys)))
    report = dict(status='passed', records_checked=len(audits), scalar_evaluations=evaluations,
        input_hashes_unchanged=True, records=audits,
        audit='independent matching, membership, scalar scores, balanced weights, chromosome bootstrap and leave-out')
    save_json(ROOT / 'results/summary/independent_audit.json', report)
    print(json.dumps(report, indent=2), flush=True)


if __name__ == '__main__':
    main()
