#!/usr/bin/env python3
"""Conditional LD-unit spatial shifts, not a null of no genetic association."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_motif_perturbation_pilot import CELLS, Intervals, METHODS


def rng_for(label):
    seed = int.from_bytes(hashlib.sha256(("motif-spatial-20261021:" + label).encode()).digest()[:8], "little")
    return np.random.default_rng(seed)


def clip_intervals(rows, start, end):
    if rows is None:
        return np.empty((0, 2), dtype=np.int64)
    selected = rows[(rows[:, 0] < end) & (rows[:, 1] > start)].copy()
    if len(selected):
        selected[:, 0] = np.maximum(selected[:, 0], start)
        selected[:, 1] = np.minimum(selected[:, 1], end)
    return selected


class Axis:
    """Concatenated half-open genomic intervals; coordinates can be half bases."""
    def __init__(self, intervals):
        self.intervals = np.asarray(intervals, dtype=np.int64).reshape(-1, 2)
        lengths = self.intervals[:, 1] - self.intervals[:, 0]
        assert (lengths > 0).all()
        assert not len(lengths) or np.all(self.intervals[1:, 0] >= self.intervals[:-1, 1])
        self.cumulative = np.r_[0, np.cumsum(lengths)]
        self.length = int(lengths.sum())

    def map(self, points):
        points = np.asarray(points, dtype=float)
        if not self.length:
            return np.full(points.shape, np.nan)
        indices = np.searchsorted(self.intervals[:, 0], points, side="right") - 1
        safe = np.maximum(indices, 0)
        valid = (indices >= 0) & (points < self.intervals[safe, 1])
        return np.where(valid, self.cumulative[safe] + points - self.intervals[safe, 0], np.nan)

    def track(self, intervals):
        """Intersection with an annotation, projected onto this axis."""
        result = []
        for a, b in intervals:
            left = np.searchsorted(self.intervals[:, 1], a, side="right")
            right = np.searchsorted(self.intervals[:, 0], b, side="left")
            for i in range(left, right):
                start, end = max(a, self.intervals[i, 0]), min(b, self.intervals[i, 1])
                if start < end:
                    result.append([self.cumulative[i] + start - self.intervals[i, 0],
                                   self.cumulative[i] + end - self.intervals[i, 0]])
        if not result:
            return np.empty((0, 2), dtype=np.int64)
        merged = []
        for start, end in sorted(result):
            if merged and start <= merged[-1][1]:
                merged[-1][1] = max(end, merged[-1][1])
            else:
                merged.append([start, end])
        return np.asarray(merged, dtype=np.int64)


def contains(intervals, points):
    if not len(intervals):
        return np.zeros(np.shape(points), dtype=bool)
    idx = np.searchsorted(intervals[:, 0], points, side="right") - 1
    return (idx >= 0) & (points < intervals[np.maximum(idx, 0), 1])


def shift_scores(x, centers, weights, track, length, fractions):
    """Joint shift for every SNP in a unit; weights may have two methods."""
    result = np.zeros((len(fractions), weights.shape[1]))
    if not length or not len(track) or not len(x):
        return result
    assert np.isfinite(x).all() and np.isfinite(centers).all()
    assert ((x >= 0) & (x < length)).all()
    for start in range(0, len(fractions), 256):
        offsets = np.floor(fractions[start:start + 256] * length)[:, None]
        a, b = (x[None, :] - offsets) % length, (centers[None, :] - offsets) % length
        hit = contains(track, a) & contains(track, b)
        result[start:start + len(offsets)] = hit.astype(float) @ weights
    return result


def upper_p(reference, observed):
    reference = np.sort(reference)
    return (1 + len(reference) - np.searchsorted(reference, np.asarray(observed) - 1e-12, side="left")) / (len(reference) + 1)


def wilson(count, n):
    p, z = count / n, 1.959963984540054
    denominator = 1 + z*z/n
    center = (p + z*z/(2*n)) / denominator
    radius = z * np.sqrt(p*(1-p)/n + z*z/(4*n*n)) / denominator
    return float(center - radius), float(center + radius)


def main(args):
    args.out.mkdir(parents=True, exist_ok=False)
    source = args.pilot / "results" / args.trait
    targets = pd.read_csv(source / "targets.tsv.gz", sep="\t", dtype={"hg38_chrom": str})
    variant = targets.drop_duplicates("variant_key").set_index("variant_key")
    weights = targets.pivot(index="variant_key", columns="method", values="pip").reindex(
        index=variant.index, columns=list(METHODS)).fillna(0)
    membership = pd.read_csv(args.ld / "unit_membership.tsv", sep="\t", dtype={"chrom": str})
    membership = membership.loc[membership.threshold.eq(.1)]
    unit_lookup = membership.set_index("locus_id").unit_id
    variant["unit_id"] = variant.locus_id.map(unit_lookup)
    assert variant.unit_id.notna().all()
    annotation = {}
    receipts = json.loads((args.pilot / "resources/receipt.json").read_text())
    for cell in CELLS:
        fp = Intervals([args.source / "input" / f"{cell}_NDR_Called_Footprints.bed"])
        dnase = Intervals([Path(r["path"]) for r in receipts["files"] if r["cell"] == cell])
        annotation[cell] = (fp, dnase)
    # Read only selected-target rows; do not use controls for this endpoint.
    selected = []
    for chunk in pd.read_csv(source / "allele_scores.tsv.gz", sep="\t", chunksize=100000):
        selected.append(chunk.loc[chunk.variant_key.isin(variant.index)])
    scores = pd.concat(selected, ignore_index=True)
    motifs = sorted(scores.motif_id.unique())
    assert len(motifs) == 14 and len(scores) == 14 * len(variant)
    by_motif = {motif: frame.set_index("variant_key") for motif, frame in scores.groupby("motif_id")}
    n_ref, n_cal, n_chr = 9999, 1000, 1999
    length = 1 + n_ref + n_cal + n_chr
    endpoints = ("FOODIE_within_DNase", "FOODIE_raw_shift", "DNase_union_shift")
    total = np.zeros((len(CELLS), 3, 14, length, 2))
    top = np.zeros_like(total)
    top_id = {}
    contributions, axis_qc = [], []
    for unit_id, v in variant.groupby("unit_id", sort=False):
        metadata = membership.loc[membership.unit_id.eq(unit_id)].iloc[0]
        chrom = "chr" + str(metadata.chrom).removeprefix("chr")
        start, end = int(metadata.unit_start), int(metadata.unit_end)
        whole_axis = Axis([[start, end]])
        x = v.hg38_pos.to_numpy(dtype=int) - 1
        assert ((x >= start) & (x < end)).all()
        fractions = np.r_[0., rng_for(args.trait + unit_id + ":reference").random(n_ref),
                          rng_for(args.trait + unit_id + ":calibration").random(n_cal),
                          rng_for(args.trait + chrom + ":chromosome").random(n_chr)]
        for ci, cell in enumerate(CELLS):
            fp, dnase = annotation[cell]
            f = clip_intervals(fp.data.get(chrom), start, end)
            d = clip_intervals(dnase.data.get(chrom), start, end)
            accessible = Axis(d)
            tracks = [accessible.track(f), whole_axis.track(f), whole_axis.track(d)]
            axes = [accessible, whole_axis, whole_axis]
            axis_qc.append(dict(unit_id=unit_id, cell=cell, unit_bp=end-start,
                                dnase_bp=accessible.length, foodie_bp=int((f[:, 1]-f[:, 0]).sum()),
                                foodie_within_dnase_bp=int(np.diff(tracks[0], axis=1).sum())))
            for mi, motif in enumerate(motifs):
                s = by_motif[motif].loc[v.index]
                modulation = s.modulation.abs().to_numpy()
                centers = x + s.center_offset.to_numpy()
                for ei, (axis, track) in enumerate(zip(axes, tracks)):
                    ax, ac = axis.map(x), axis.map(centers)
                    valid = np.isfinite(ax) & np.isfinite(ac) & (modulation > 0)
                    w = weights.loc[v.index].to_numpy() * modulation[:, None]
                    contribution = shift_scores(ax[valid], ac[valid], w[valid], track,
                                                axis.length, fractions)
                    total[ci, ei, mi] += contribution
                    for method_i, method in enumerate(METHODS):
                        if contribution[0, method_i] > top[ci, ei, mi, 0, method_i]:
                            top[ci, ei, mi, :, method_i] = contribution[:, method_i]
                            top_id[(ci, ei, mi, method_i)] = unit_id
                        contributions.append(dict(
                            trait=args.trait, unit_id=unit_id, cell=cell, endpoint=endpoints[ei],
                            motif_id=motif, method=method, observed=contribution[0, method_i],
                            null_mean=float(contribution[1:1+n_ref, method_i].mean()),
                            eligible_target_snvs=int((valid & (weights.loc[v.index, method].to_numpy() > 0)).sum()),
                        ))
        print(f"{args.trait}: shifted {unit_id}", flush=True)
    results = []
    for ci, cell in enumerate(CELLS):
        for ei, endpoint in enumerate(endpoints):
            for mi, motif in enumerate(motifs):
                for method_i, method in enumerate(METHODS):
                    values = total[ci, ei, mi, :, method_i]
                    best = top[ci, ei, mi, :, method_i]
                    observed, reference = float(values[0]), values[1:1+n_ref]
                    pseudo = values[1+n_ref:1+n_ref+n_cal]
                    pseudo_p = upper_p(reference, pseudo)
                    rejection05 = int((pseudo_p <= .05).sum())
                    lo, hi = wilson(rejection05, n_cal)
                    p = float(upper_p(reference, observed))
                    sd = float(reference.std(ddof=1))
                    gate = "internal_mc_pass" if hi <= .075 else "internal_mc_fail_or_unstable"
                    if sd == 0:
                        gate = "zero_null_variance_review" if observed != reference[0] else "noninformative"
                    chr_ref = values[1+n_ref+n_cal:]
                    loo_p = float(upper_p(reference-best[1:1+n_ref], observed-best[0]))
                    results.append(dict(
                        trait=args.trait, method=method, cell=cell, motif_id=motif, endpoint=endpoint,
                        observed=observed, null_mean=float(reference.mean()), null_sd=sd,
                        null_q95=float(np.quantile(reference, .95)),
                        p_spatial_conditional=p if gate == "internal_mc_pass" else np.nan,
                        p_raw_mc_for_audit=p, mc_se=float(np.sqrt(p*(1-p)/(n_ref+1))),
                        calibration_status=gate, calibration_reject_005=rejection05/n_cal,
                        calibration_005_wilson_low=lo, calibration_005_wilson_high=hi,
                        calibration_reject_001=float((pseudo_p <= .01).mean()),
                        p_chromosome_coupled=float(upper_p(chr_ref, observed)),
                        dominant_unit=top_id.get((ci, ei, mi, method_i), ""),
                        dominant_unit_share=best[0]/observed if observed > 0 else np.nan,
                        p_remove_dominant_unit=loo_p,
                        biological_exchangeability_validated=False,
                    ))
    pd.DataFrame(results).to_csv(args.out / "conditional_null_results.tsv", sep="\t", index=False)
    pd.DataFrame(contributions).to_csv(args.out / "unit_contributions.tsv.gz", sep="\t", index=False)
    pd.DataFrame(axis_qc).to_csv(args.out / "axis_qc.tsv", sep="\t", index=False)
    np.savez_compressed(args.out / "null_draws.npz", totals=total, dominant=top,
                        cells=np.array(CELLS), endpoints=np.array(endpoints), motifs=np.array(motifs),
                        methods=np.array(list(METHODS)))
    summary = dict(trait=args.trait, status="conditional_spatial_calibration_complete",
                   reference_shifts=n_ref, pseudo_observations=n_cal, chromosome_coupled_shifts=n_chr,
                   tests=len(results), primary_tests=sum(r["endpoint"] == endpoints[0] for r in results),
                   calibration_status_counts=pd.Series([r["calibration_status"] for r in results]).value_counts().to_dict(),
                   code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                   claim="Conditional spatial randomization only; internal calibration is not biological validation.")
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("pilot", "source", "ld", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--trait", required=True)
    main(p.parse_args())
