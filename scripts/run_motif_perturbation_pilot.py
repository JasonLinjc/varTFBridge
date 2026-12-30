#!/usr/bin/env python3
"""Descriptive, allele-aware pilot; no calibrated test or combined posterior."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

BASES = "ACGT"
METHODS = {"FINEMAP": "finemap_pip", "GCTB": "gctb_PIP"}
CELLS = ("K562", "GM12878", "HepG2")
MAF_BINS = [0, .001, .005, .01, .05, .1, .2, .5]
QC_FLAGS = [
    "gctb_rhat_flag", "gctb_rhat_missing_or_nonfinite", "gctb_pip_invalid",
    "gctb_skeptical", "cross_reference_af_difference_gt01",
]
COLS = [
    "variant_key", "rsid", "locus_id", "oversized", "ref", "alt", "hg38_chrom",
    "hg38_pos", "maf", "finemap_pip", "gctb_PIP", "gwas_beta_alt",
    "reference_status", "normalized_duplicate_key", "finemap_duplicate_key",
    "low_ld_mac_lt20", "gctb_match_status",
] + QC_FLAGS


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for part in iter(lambda: handle.read(2**20), b""):
            h.update(part)
    return h.hexdigest()


def write_json(path, value):
    with Path(path).open("x") as handle:
        json.dump(value, handle, indent=2)
        handle.write("\n")


def reverse_complement(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def mutation(ref, alt):
    return min(ref + ">" + alt, reverse_complement(ref) + ">" + reverse_complement(alt))


def stable_order(key):
    return hashlib.sha256(("foodie-pilot-20261021:" + key).encode()).hexdigest()


def canonical_context(seq, alt):
    """Allele-order-independent orientation used only to resolve score ties."""
    center = len(seq) // 2
    alternate = seq[:center] + alt + seq[center + 1:]
    reverse = reverse_complement(seq)
    reverse_alt = reverse_complement(alternate)
    flipped = tuple(sorted((reverse, reverse_alt))) < tuple(sorted((seq, alternate)))
    return (reverse, reverse_complement(alt), True) if flipped else (seq, alt, False)


def load_pwms(path, panel):
    counts, current = {}, None
    with Path(path).open() as handle:
        for line in handle:
            if line.startswith(">"):
                current = line[1:].split()[0]
                if current in panel:
                    counts[current] = {}
            elif current in panel and line.strip():
                counts[current][line[0]] = [float(x) for x in re.findall(r"[\d.]+", line[1:])]
    assert set(counts) == set(panel)
    pwms = {}
    for key, rows in counts.items():
        count = np.array([rows[b] for b in BASES], dtype=float).T
        assert count.shape[1] == 4 and np.isfinite(count).all() and (count >= 0).all()
        freq = (count + .5) / (count.sum(axis=1, keepdims=True) + 2)
        pwm = np.log2(freq / .25)
        assert pwm.max(axis=1).sum() > 0 and np.ptp(pwm, axis=1).max() > 0
        pwms[key] = pwm
    return pwms


def score_batch(sequences, alts, pwm):
    """Scan SNP-spanning windows; same chosen alignment for both alleles."""
    if not sequences:
        return np.empty((0, 6))
    length = len(sequences[0])
    center, width = length // 2, len(pwm)
    assert length % 2 == 1 and center >= width - 1
    assert all(len(s) == length and not set(s) - set(BASES) for s in sequences)
    assert all(len(a) == 1 and a in BASES for a in alts)
    canonical = [canonical_context(s, a) for s, a in zip(sequences, alts)]
    sequences, alts, flipped = zip(*canonical)
    flipped = np.array(flipped, dtype=bool)
    lut = np.full(256, -1, dtype=np.int8)
    for i, b in enumerate(BASES):
        lut[ord(b)] = i
    encoded = lut[np.frombuffer("".join(sequences).encode(), dtype=np.uint8)].reshape(-1, length)
    alternate = lut[np.frombuffer("".join(alts).encode(), dtype=np.uint8)]
    best = np.full(len(sequences), -np.inf)
    out = np.zeros((len(sequences), 6))
    for start in range(center - width + 1, center + 1):
        for strand, matrix in enumerate((pwm, pwm[::-1, ::-1])):
            ref = sum(matrix[j, encoded[:, start + j]] for j in range(width))
            col = center - start
            alt = ref - matrix[col, encoded[:, center]] + matrix[col, alternate]
            maximum = np.maximum(ref, alt)
            # Numerical ties retain the first position/strand, independent of
            # summation order in the vector and scalar implementations.
            choose = maximum > best + 1e-12
            best[choose] = maximum[choose]
            out[choose, 0] = ref[choose]
            out[choose, 1] = alt[choose]
            out[choose, 4] = start - center + (width - 1) / 2
            out[choose, 5] = strand
    out[:, 2] = out[:, 1] - out[:, 0]
    out[:, 3] = np.maximum(0, best / pwm.max(axis=1).sum()) * (
        out[:, 2] / np.ptp(pwm, axis=1).max()
    )
    out[flipped, 4] *= -1
    out[flipped, 5] = 1 - out[flipped, 5]
    assert np.isfinite(out).all() and (np.abs(out[:, 3]) <= 1 + 1e-10).all()
    return out


def score_scalar(seq, alt, pwm):
    """Independent slow oracle using explicit reversed sequence windows."""
    center, width = len(seq) // 2, len(pwm)
    assert len(alt) == 1 and alt in BASES and not set(seq) - set(BASES)
    seq, alt, flipped = canonical_context(seq, alt)
    alternate = seq[:center] + alt + seq[center + 1:]
    candidates = []
    for start in range(center - width + 1, center + 1):
        for strand in (0, 1):
            a, b = seq[start:start + width], alternate[start:start + width]
            if strand:
                a, b = reverse_complement(a), reverse_complement(b)
            ref = sum(pwm[j, BASES.index(base)] for j, base in enumerate(a))
            alt_score = sum(pwm[j, BASES.index(base)] for j, base in enumerate(b))
            candidates.append((ref, alt_score, start - center + (width - 1) / 2, strand))
    selected = candidates[0]
    for candidate in candidates[1:]:
        if max(candidate[:2]) > max(selected[:2]) + 1e-12:
            selected = candidate
    ref, alt_score, offset, strand = selected
    delta = alt_score - ref
    modulation = max(0, max(ref, alt_score) / sum(max(row) for row in pwm)) * (
        delta / max(max(row) - min(row) for row in pwm)
    )
    return np.array([ref, alt_score, delta, modulation,
                     -offset if flipped else offset, 1 - strand if flipped else strand])


class Intervals:
    def __init__(self, paths):
        raw = defaultdict(list)
        for path in paths:
            opener = gzip.open if str(path).endswith(".gz") else open
            with opener(path, "rt") as handle:
                for line in handle:
                    parts = line.rstrip().split("\t")
                    if len(parts) < 3 or not parts[0].startswith("chr"):
                        continue
                    start, end = int(parts[1]), int(parts[2])
                    assert 0 <= start < end
                    raw[parts[0]].append((start, end))
        self.data = {}
        for chrom, rows in raw.items():
            merged = []
            for start, end in sorted(rows):
                if merged and start <= merged[-1][1]:
                    merged[-1][1] = max(end, merged[-1][1])
                else:
                    merged.append([start, end])
            self.data[chrom] = np.array(merged, dtype=np.int64)

    def contains(self, chrom, points):
        points = np.asarray(points)
        if chrom not in self.data:
            return np.zeros(len(points), dtype=bool)
        intervals = self.data[chrom]
        indices = np.searchsorted(intervals[:, 0], points, side="right") - 1
        return (indices >= 0) & (points < intervals[np.maximum(indices, 0), 1])

    @property
    def bases(self):
        return sum(int((a[:, 1] - a[:, 0]).sum()) for a in self.data.values())


def chunks(path, saturated, counters=None):
    for d in pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                         usecols=COLS, chunksize=100000):
        common = d.reference_status.eq("reference_validated_normalized")
        for col in ("normalized_duplicate_key", "finemap_duplicate_key", "low_ld_mac_lt20", "oversized"):
            assert d[col].isin(["True", "False"]).all(), col
            common &= d[col].eq("False")
        for method, column in METHODS.items():
            p = pd.to_numeric(d[column], errors="coerce")
            eligible = common & p.between(0, 1)
            if method == "FINEMAP":
                eligible &= ~d.locus_id.isin(saturated)
            else:
                eligible &= d.gctb_match_status.eq("exact_hg38_allele_pair")
                for flag in QC_FLAGS:
                    # Empty flags cannot be treated as passing QC.
                    eligible &= d[flag].eq("False")
            if counters is not None:
                counters[method + "_input_rows"] += len(d)
                counters[method + "_eligible_rows"] += int(eligible.sum())
                counters[method + "_excluded_valid_pip_mass"] += float(p[p.between(0, 1) & ~eligible].sum())
            sub = d.loc[eligible].copy()
            sub["pip"] = p.loc[eligible]
            sub["method"] = method
            sub["is_snv"] = sub.ref.isin(list(BASES)) & sub.alt.isin(list(BASES)) & sub.ref.ne(sub.alt)
            maf = pd.to_numeric(sub.maf, errors="coerce")
            sub["valid_maf"] = maf.between(0, .5)
            sub["maf_bin"] = np.clip(np.searchsorted(MAF_BINS, maf, side="right") - 1, 0, 6)
            yield method, sub


def strata(frame):
    result = frame.copy()
    result["substitution"] = [mutation(r, a) for r, a in zip(result.ref, result.alt)]
    result["stratum"] = (
        result.locus_id + "|" + result.maf_bin.astype(str) + "|" + result.substitution
    )
    return result


def select_variants(path, saturated, out, candidate_limit=32):
    counters = Counter()
    targets, indels = [], []
    for method, d in chunks(path, saturated, counters):
        high = d.loc[d.pip.ge(.1)]
        indels.append(high.loc[~high.is_snv])
        targets.append(high.loc[high.is_snv])
    targets = pd.concat(targets, ignore_index=True)
    assert len(targets), "No eligible targets"
    pd.concat(indels, ignore_index=True).assign(
        score_status="unscored_indel_pending_validation"
    ).to_csv(out / "unscored_indels.tsv.gz", sep="\t", index=False)
    counters["target_snvs"] = len(targets)
    counters["unscored_indels"] = sum(len(d) for d in indels)
    targets = strata(targets)
    needed = {m: set(targets.loc[targets.method.eq(m) & targets.valid_maf, "stratum"])
              for m in METHODS}
    reservoirs = {}
    for method, d in chunks(path, saturated):
        d = strata(d.loc[d.is_snv & d.valid_maf & d.pip.lt(.01)])
        d = d.loc[d.stratum.isin(needed[method])].copy()
        d["sample_order"] = d.variant_key.map(stable_order)
        for key, group in d.groupby("stratum", sort=False):
            reservoir_key = (method, key)
            previous = reservoirs.get(reservoir_key)
            if previous is not None:
                group = pd.concat([previous, group])
            reservoirs[reservoir_key] = group.sort_values(
                ["sample_order", "variant_key"], kind="stable"
            ).head(candidate_limit)
    controls = pd.concat(reservoirs.values(), ignore_index=True) if reservoirs else targets.iloc[:0].copy()
    counters["candidate_controls_method_rows"] = len(controls)
    return targets, controls, counters


def sequence_and_match(targets, controls, fasta_path, flank, out, control_limit=8):
    from pyfaidx import Fasta

    variants = pd.concat([targets, controls]).drop_duplicates("variant_key").copy()
    variants["chrom"] = variants.hg38_chrom.map(lambda x: "chr" + x.removeprefix("chr"))
    variants["pos0"] = variants.hg38_pos.astype(int) - 1
    fasta = Fasta(str(fasta_path), as_raw=True, sequence_always_upper=True, rebuild=False)
    sequences, statuses, gc = [], [], []
    for row in variants.itertuples():
        if row.chrom not in fasta or row.pos0 < flank or row.pos0 + flank >= len(fasta[row.chrom]):
            seq, status = "", "sequence_boundary"
        else:
            seq = str(fasta[row.chrom][row.pos0 - flank:row.pos0 + flank + 1])
            status = "scored"
            if len(seq) != 2 * flank + 1 or set(seq) - set(BASES):
                status = "ambiguous_or_incomplete_sequence"
            elif seq[flank] != row.ref:
                status = "ref_mismatch"
        sequences.append(seq)
        statuses.append(status)
        context = seq[flank - 25:flank + 26] if status == "scored" else ""
        gc.append(min(9, int(10 * (context.count("G") + context.count("C")) / 51))
                  if context else -1)
    fasta.close()
    variants["sequence"], variants["score_status"], variants["gc_bin"] = sequences, statuses, gc
    index = variants.set_index("variant_key")
    groups = defaultdict(list)
    for row in controls.itertuples():
        meta = index.loc[row.variant_key]
        if meta.score_status == "scored":
            groups[(row.method, row.stratum, int(meta.gc_bin))].append(row.variant_key)
    pairs, match_counts = [], []
    for row in targets.itertuples():
        meta = index.loc[row.variant_key]
        found = []
        if meta.score_status == "scored" and row.valid_maf:
            found = sorted(set(groups.get((row.method, row.stratum, int(meta.gc_bin)), [])),
                           key=lambda key: (stable_order(key), key))[:control_limit]
        match_counts.append(len(found))
        pairs.extend({"method": row.method, "target": row.variant_key, "control": key,
                      "locus_id": row.locus_id, "gc_bin": int(meta.gc_bin),
                      "stratum": row.stratum} for key in found)
    targets = targets.copy()
    targets["controls"] = match_counts
    targets["score_status"] = targets.variant_key.map(index.score_status)
    targets["gc_bin"] = targets.variant_key.map(index.gc_bin)
    pairs = pd.DataFrame(pairs, columns=["method", "target", "control", "locus_id", "gc_bin", "stratum"])
    targets.to_csv(out / "targets.tsv.gz", sep="\t", index=False)
    controls.to_csv(out / "candidate_controls.tsv.gz", sep="\t", index=False)
    pairs.to_csv(out / "matched_pairs.tsv.gz", sep="\t", index=False)
    variants.drop(columns="sequence").to_csv(out / "sequence_qc.tsv.gz", sep="\t", index=False)
    needed = set(targets.variant_key) | set(pairs.control)
    variants = variants.loc[variants.variant_key.isin(needed) & variants.score_status.eq("scored")].reset_index(drop=True)
    return targets, pairs, variants


def main(args):
    args.out.mkdir(parents=True, exist_ok=False)
    panel = pd.read_csv(args.resources / "motif_panel.tsv", sep="\t", keep_default_na=False)
    pwms = load_pwms(args.pfms, set(panel.motif_id))
    source = args.panel / "traits" / args.trait
    qc = pd.read_csv(source / "locus_qc.tsv", sep="\t", dtype=str)
    saturated = set(qc.loc[qc.kmax10_saturation_screen.eq("True"), "locus_id"])
    input_path = source / "finemap_gctb_all.tsv.gz"
    targets, controls, counters = select_variants(
        input_path, saturated, args.out, args.candidate_limit
    )
    print(json.dumps(dict(counters)), flush=True)
    flank = max(25, max(map(len, pwms.values())) - 1)
    targets, pairs, variants = sequence_and_match(
        targets, controls, args.fasta, flank, args.out, args.control_limit
    )
    receipt = json.loads((args.resources / "receipt.json").read_text())
    layers, input_paths = {}, [input_path, source / "locus_qc.tsv", args.pfms,
                              args.resources / "motif_panel.tsv", args.resources / "receipt.json"]
    for cell in CELLS:
        fp = args.source / "input" / f"{cell}_NDR_Called_Footprints.bed"
        layers[(cell, "FOODIE_raw")] = Intervals([fp])
        input_paths.append(fp)
        paths = []
        for record in receipt["files"]:
            if record["cell"] != cell:
                continue
            path = Path(record["path"])
            assert sha(path) == record["sha256"]
            paths.append(path)
            layers[(cell, f"DNase_rep{record['replicate']}")] = Intervals([path])
        layers[(cell, "DNase_union")] = Intervals(paths)
        input_paths.extend(paths)
    pd.DataFrame([dict(cell=c, layer=l, union_bases=v.bases) for (c, l), v in layers.items()]).to_csv(
        args.out / "annotation_coverage.tsv", sep="\t", index=False
    )
    variant_index = {key: i for i, key in enumerate(variants.variant_key)}
    sequences, alts = list(variants.sequence), list(variants.alt)
    prepared = {}
    for method in METHODS:
        t = targets.loc[targets.method.eq(method) & targets.score_status.eq("scored")].reset_index(drop=True)
        vix = np.array([variant_index[k] for k in t.variant_key], dtype=int)
        lookup = {k: i for i, k in enumerate(t.variant_key)}
        p = pairs.loc[pairs.method.eq(method)]
        pix = np.array([lookup[k] for k in p.target], dtype=int)
        cix = np.array([variant_index[k] for k in p.control], dtype=int)
        prepared[method] = (t, vix, pix, cix)
    aggregate = []
    with gzip.open(args.out / "allele_scores.tsv.gz", "wt") as handle, gzip.open(
        args.out / "locus_contributions.tsv.gz", "wt"
    ) as lh:
        locus_header = True
        for number, (motif, pwm) in enumerate(pwms.items()):
            scores = np.vstack([score_batch(sequences[start:start + 10000], alts[start:start + 10000], pwm)
                                for start in range(0, len(sequences), 10000)])
            for i in np.linspace(0, len(sequences) - 1, min(50, len(sequences)), dtype=int):
                np.testing.assert_allclose(scores[i], score_scalar(sequences[i], alts[i], pwm), atol=1e-10)
            scored = variants[["variant_key"]].copy()
            scored["motif_id"] = motif
            for j, name in enumerate(["ref_score", "alt_score", "delta_alt_ref", "modulation",
                                      "center_offset", "reverse_strand"]):
                scored[name] = scores[:, j]
            scored.to_csv(handle, sep="\t", index=False, header=number == 0)
            for (cell, layer), intervals in layers.items():
                hit = np.zeros(len(variants), dtype=bool)
                for chrom, group in variants.groupby("chrom", sort=False):
                    idx = group.index.to_numpy()
                    pos = group.pos0.to_numpy()
                    hit[idx] = intervals.contains(chrom, pos) & intervals.contains(chrom, pos + scores[idx, 4])
                values = np.abs(scores[:, 3]) * hit
                for method, (t, vix, pix, cix) in prepared.items():
                    expectation = np.bincount(pix, weights=values[cix], minlength=len(t))
                    expectation /= np.maximum(t.controls.to_numpy(), 1)
                    matched = t.controls.ge(3).to_numpy()
                    pip = t.pip.to_numpy()
                    contributions = pd.DataFrame({
                        "locus_id": t.locus_id, "targets": 1, "pip_mass": pip,
                        "overlap_targets": hit[vix].astype(int),
                        "observed_all": pip * values[vix],
                        "matched_targets": matched.astype(int), "matched_pip_mass": pip * matched,
                        "observed_matched": pip * values[vix] * matched,
                        "expected_matched": pip * expectation * matched,
                    }).groupby("locus_id", sort=False).sum().reset_index()
                    meta = dict(trait=args.trait, motif_id=motif,
                                human_tf_symbols=panel.set_index("motif_id").loc[motif, "human_tf_symbols"],
                                method=method, cell=cell, layer=layer)
                    contributions = contributions.assign(**meta)
                    contributions.to_csv(lh, sep="\t", index=False, header=locus_header)
                    locus_header = False
                    numeric = contributions.select_dtypes(include="number").sum().to_dict()
                    aggregate.append(dict(meta, **numeric, loci=len(contributions),
                                          matched_loci=int(contributions.matched_targets.gt(0).sum())))
            print(f"Finished {args.trait} {motif} ({number + 1}/{len(pwms)})", flush=True)
    pd.DataFrame(aggregate).to_csv(args.out / "descriptive_comparison.tsv", sep="\t", index=False)
    summary = {
        "trait": args.trait, "status": "complete_descriptive_pilot",
        "counts": dict(counters), "scored_unique_variants": len(variants),
        "matching": {
            m: {"targets": len(t), "matched_ge3": int(t.controls.ge(3).sum()),
                "sequence_qc": dict(Counter(t.score_status)),
                "control_count_distribution": {str(k): int(v) for k, v in t.controls.value_counts().items()}}
            for m in METHODS for t in [targets.loc[targets.method.eq(m)]]
        },
        "sequence_flank": flank, "gc_context_bases": 51, "motifs": len(pwms),
        "candidate_limit": args.candidate_limit, "control_limit": args.control_limit,
        "scalar_checks_per_motif": min(50, len(variants)),
        "scientific_boundary": "Descriptive only; no P values/FDR/LD-calibrated inference.",
        "fasta": str(args.fasta),
        "fasta_sha256": sha(args.fasta),
        "input_sha256": {str(p): sha(p) for p in input_paths},
        "code_sha256": sha(__file__),
    }
    write_json(args.out / "summary.json", summary)
    print(json.dumps(summary["matching"]), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("panel", "source", "resources", "pfms", "fasta", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--trait", required=True, choices=["MCH", "MCV", "RBCDW"])
    parser.add_argument("--candidate-limit", type=int, default=32)
    parser.add_argument("--control-limit", type=int, default=8)
    main(parser.parse_args())
