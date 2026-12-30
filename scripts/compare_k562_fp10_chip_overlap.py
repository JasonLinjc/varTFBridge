#!/usr/bin/env python3
"""Compare FP10 BEDs against the cell-matched clustered TF ChIP union."""

import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
METHODS = {
    "DNase FP": ("K562METHOD29EXT10.K562.DNaseFP10.hg38.bed3", "#009E73"),
    "New FOODIE": ("FOODIE260818EXT1020.K562.FOODIE.FP10.hg38.bed3", "#D55E00"),
    "cFOOT": ("FOOTTRACK20260907.K562.FootTrack.FP10.hg38.bed3", "#0072B2"),
}
HEPG2_METHODS = {
    "DNase FP (rep 1)": ("HepG2.DNaseFP.ENCFF176SWF.FP10.hg38.bed3", "#009E73"),
    "DNase FP (rep 2)": ("HepG2.DNaseFP.ENCFF313NJX.FP10.hg38.bed3", "#009E73"),
    "New FOODIE": ("FOODIE260818EXT10.HepG2.FOODIE.FP10.hg38.bed3", "#D55E00"),
    "cFOOT": ("FOOTTRACK20260907.HepG2.FootTrack.FP10.hg38.bed3", "#0072B2"),
}
GM12878_METHODS = {
    "DNase FP": ("GM12878.DNaseFP.ENCFF219AYP.FP10.hg38.bed3", "#009E73"),
    "New FOODIE": ("FOODIE260818EXT1020.GM12878.FOODIE.FP10.hg38.bed3", "#D55E00"),
}
CELL_METHODS = {"K562": METHODS, "HepG2": HEPG2_METHODS, "GM12878": GM12878_METHODS}


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_csv(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run_to_file(command, path):
    with path.open("wb") as handle:
        subprocess.run(command, stdout=handle, check=True,
                       env={**os.environ, "LC_ALL": "C"})


def prepare_bed(source, work, stem, merge=True):
    """Filter autosomes, sort, and optionally merge; NEVER extend FP10 again."""
    raw, ordered = work / f"{stem}.raw.bed", work / f"{stem}.sorted.bed"
    n, bp = 0, 0
    opener = gzip.open(source, "rt") if source.suffix == ".gz" else source.open()
    with opener as source_handle, raw.open("w") as output:
        for line in source_handle:
            if line.startswith(("#", "track", "browser")):
                continue
            fields = line.split()
            if len(fields) < 3 or fields[0] not in AUTOSOMES:
                continue
            start, end = int(fields[1]), int(fields[2])
            if not 0 <= start < end:
                raise ValueError(f"Invalid BED interval in {source}: {line}")
            if not merge and end - start != 1:
                raise ValueError("Background must use one-base SNP intervals")
            output.write(f"{fields[0]}\t{start}\t{end}\n")
            n += 1
            bp += end - start
    run_to_file(["sort", "-k1,1", "-k2,2n", "-k3,3n", str(raw)], ordered)
    if not merge:
        # Different SNP IDs can share a coordinate. Preserve the existing
        # record-based background rather than changing its weighting silently.
        return ordered, n, bp
    union = work / f"{stem}.union.bed"
    run_to_file(["bedtools", "merge", "-i", str(ordered)], union)
    n, bp = 0, 0
    with union.open() as handle:
        for line in handle:
            fields = line.split()
            n += 1
            bp += int(fields[2]) - int(fields[1])
    return union, n, bp


def prepare_blocks(block_dir, work):
    intervals = []
    for index in range(200):
        path = block_dir / f"hg38_22chrwise_200blocks.{index}.bed"
        with path.open() as handle:
            for line in handle:
                chrom, start, end, *_ = line.split()
                if chrom in AUTOSOMES:
                    intervals.append((chrom, int(start), int(end), index))
    intervals.sort()
    previous = None
    path = work / "blocks.bed"
    with path.open("w") as output:
        for chrom, start, end, index in intervals:
            if start < 0 or end <= start:
                raise ValueError("Invalid jackknife block interval")
            if previous and chrom == previous[0] and start < previous[1]:
                raise ValueError("Overlapping jackknife blocks would double-count SNPs")
            previous = (chrom, end)
            output.write(f"{chrom}\t{start}\t{end}\t{index}\n")
    return path


def intersect(a, b, output):
    run_to_file(["bedtools", "intersect", "-sorted", "-a", str(a),
                 "-b", str(b), "-u"], output)
    return output


def counts_by_block(blocks, features, work):
    output = work / f"{features.stem}.counts.bed"
    run_to_file(["bedtools", "intersect", "-sorted", "-a", str(blocks),
                 "-b", str(features), "-c"], output)
    counts = np.zeros(200, dtype=np.int64)
    with output.open() as handle:
        for line in handle:
            fields = line.split()
            counts[int(fields[3])] += int(fields[4])
    return counts


def jackknife_se(estimates):
    return math.sqrt((len(estimates) - 1) / len(estimates)
                     * np.square(estimates - estimates.mean()).sum())


def summarize(n, a, b, ab):
    n_total, a_total, b_total, ab_total = (int(x.sum()) for x in (n, a, b, ab))
    if (a > n).any() or (b > n).any() or (ab > np.minimum(a, b)).any():
        raise ValueError("Invalid subset counts")
    if not (n > 0).all() or min(a_total, b_total) <= 0:
        raise ValueError("Empty background blocks or annotations")
    denominator = (a_total - a).astype(float) * (b_total - b)
    if (denominator <= 0).any():
        raise ValueError("Undefined leave-one-block-out excess overlap")
    estimate = ab_total * n_total / (a_total * b_total)
    loo = (ab_total - ab).astype(float) * (n_total - n) / denominator
    se = jackknife_se(loo)
    return {
        "background_snps": n_total,
        "snps_in_annotation": a_total,
        "snps_in_chip": b_total,
        "snps_in_annotation_and_chip": ab_total,
        "chip_overlap_percent": 100 * ab_total / a_total,
        "excess_overlap": estimate,
        "jackknife_se": se,
        "ci95_low": estimate - 1.96 * se,
        "ci95_high": estimate + 1.96 * se,
    }, loo


def plot(rows, output, cell="K562", methods=None, reference_label=None):
    methods = methods or METHODS
    fig, ax = plt.subplots(figsize=(10, 4.8) if len(rows) > 3 else (9, 4.2))
    for i, row in enumerate(rows):
        value, error = row["excess_overlap"], 1.96 * row["jackknife_se"]
        color = methods[row["method"]][1]
        ax.barh(i, value, height=.52, color=color, xerr=error,
                error_kw={"capsize": 4, "elinewidth": 1.2, "ecolor": "#333333"})
        ax.text(value + error + .12, i,
                f"{value:.3f}×  ({row['chip_overlap_percent']:.2f}% in ChIP)",
                va="center", fontsize=10)
    ax.set_yticks(range(len(rows)), [r["method"] for r in rows])
    ax.invert_yaxis()
    high = max(r["excess_overlap"] + 1.96 * r["jackknife_se"] for r in rows)
    ax.set_xlim(0, max(11.5, high * 1.43))
    ax.axvline(1, color="#777777", ls="--", lw=1)
    ax.set_xlabel(f"Fold excess overlap with {cell} TF ChIP-seq peak union")
    title = f"{cell} footprints extended ±10 bp"
    if reference_label:
        title += "\n" + reference_label
    ax.set_title(title, pad=17, fontsize=12)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", alpha=.18)
    ax.set_axisbelow(True)
    fig.text(.5, .045,
             f"{rows[0]['background_snps']:,} background SNPs · error bars: 95% block-jackknife CI\n"
             "Observed joint SNP overlap / expectation under independence; dashed line = 1×",
             ha="center", fontsize=9, color="#555555")
    fig.subplots_adjust(left=.21 if len(rows) > 3 else .15,
                        right=.985, top=.82, bottom=.25)
    for extension in ("png", "pdf", "svg"):
        fig.savefig(output / f"{cell}_FP10_TF_ChIP_excess_overlap.{extension}", dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--cell", choices=tuple(CELL_METHODS), default="K562")
    parser.add_argument("--input-dir", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--chip", type=Path, help="Override ChIP reference with a BED or BED.gz")
    parser.add_argument("--reference-manifest", type=Path)
    parser.add_argument("--reference-label")
    parser.add_argument("--validate-legacy", action="store_true")
    args = parser.parse_args()
    if args.validate_legacy and args.cell != "K562":
        parser.error("--validate-legacy is only available for K562")
    if args.chip and not args.output_dir:
        parser.error("A custom --chip requires --output-dir to preserve earlier results")
    if args.chip and args.validate_legacy:
        parser.error("Legacy reproduction requires the original clustered ChIP reference")
    root = args.root.resolve()
    input_dir = root / (args.input_dir or f"data/{args.cell}_fp10_chip_comparison")
    output = root / (args.output_dir or f"results/{args.cell}_FP10_TF_ChIP_excess_overlap")
    methods = CELL_METHODS[args.cell]
    background = root / "LDSC_20260202/data/ChIP_related/all.bg.SNPs.hg38.baseline.v1.1.bed.sorted"
    block_dir = root / "LDSC_20260202/data/ChIP_related/jackknife_200blocks_hg38"
    chip = root / (args.chip or f"data/TF_ChIP/encRegTfbsClusteredWithCells.{args.cell}.hg38.bed")
    expected = {}
    manifests = []
    if args.cell in ("K562", "HepG2"):
        manifests.append(root / "results/FOOTTRACK20260907_annotation_manifest.tsv")
    if args.cell == "K562":
        manifests.append(root / "results/K562METHOD29EXT10_annotation_manifest.tsv")
    else:
        manifests += [input_dir / "manifest.tsv", input_dir / "dnase_manifest.tsv"]
    for manifest in manifests:
        with manifest.open() as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                expected[row["stem"] + ".bed3"] = row["sha256"]
    provenance = []
    for method, (filename, _) in methods.items():
        path = input_dir / filename
        checksum = sha256(path)
        if checksum != expected[filename]:
            raise ValueError(f"BED differs from source manifest: {path}")
        provenance.append({"method": method, "path": str(path), "sha256": checksum,
                           "extension_each_side_bp": 10})
    output.mkdir(parents=True, exist_ok=True)
    records, block_records, loo_by_method = [], [], {}
    with tempfile.TemporaryDirectory(prefix=f"{args.cell.lower()}_fp10_chip_") as temp:
        work = Path(temp)
        print("Preparing shared SNP background and TF ChIP union...", flush=True)
        blocks = prepare_blocks(block_dir, work)
        bg, total_input, _ = prepare_bed(background, work, "background", merge=False)
        bg = intersect(bg, blocks, work / "background.in_blocks.bed")
        duplicate_coordinates, previous = 0, None
        with bg.open() as handle:
            for line in handle:
                duplicate_coordinates += line == previous
                previous = line
        chip_union, chip_intervals, chip_bp = prepare_bed(chip, work, "chip")
        chip_snps = intersect(bg, chip_union, work / "chip.snps.bed")
        n = counts_by_block(blocks, bg, work)
        b = counts_by_block(blocks, chip_snps, work)
        print(f"Background: {n.sum():,}; in ChIP: {b.sum():,}; outside blocks: {total_input - n.sum():,}", flush=True)

        def calculate(method, path, stem):
            union, intervals, bp = prepare_bed(path, work, stem)
            snps_a = intersect(bg, union, work / f"{stem}.snps_a.bed")
            snps_ab = intersect(snps_a, chip_union, work / f"{stem}.snps_ab.bed")
            a = counts_by_block(blocks, snps_a, work)
            ab = counts_by_block(blocks, snps_ab, work)
            result, loo = summarize(n, a, b, ab)
            result.update(method=method, extension_each_side_bp=10,
                          merged_autosomal_intervals=intervals, autosomal_bp=bp)
            return result, loo, a, ab

        for index, (method, (filename, _)) in enumerate(methods.items()):
            print(f"Calculating {method}...", flush=True)
            result, loo, a, ab = calculate(method, input_dir / filename, f"method_{index}")
            records.append(result)
            loo_by_method[method] = loo
            for block in range(200):
                block_records.append({"method": method, "block": block,
                                      "N": int(n[block]), "A": int(a[block]),
                                      "B": int(b[block]), "AB": int(ab[block]),
                                      "leave_one_out_excess_overlap": float(loo[block])})
            print(json.dumps(result), flush=True)

        if args.validate_legacy:
            legacy_paths = {
                "New FOODIE footprint": root / "data/FOODIE_latest_260818/PanCell21_NDR_FP/footprints/K562_NDR_Called_Footprints.bed",
                "ENCODE DNase footprint": root / "data/FOODIE_footprints_old/K562.DNaseFP.ENCFF771QAQ.hg38.bed",
            }
            with (root / "results/K562_ChIPseq_excess_overlap_comparison.csv").open() as handle:
                legacy = {r["annotation"]: r for r in csv.DictReader(handle)}
            for index, (label, path) in enumerate(legacy_paths.items()):
                result, _, _, _ = calculate(label, path, f"legacy_{index}")
                for key in ("background_snps", "snps_in_annotation", "snps_in_chip",
                            "snps_in_annotation_and_chip", "excess_overlap", "jackknife_se"):
                    if not math.isclose(result[key], float(legacy[label][key]), rel_tol=1e-10):
                        raise ValueError(f"Legacy reproduction mismatch: {label}, {key}")
                print(f"PASS: reproduced previous raw {label} counts, estimate, and SE", flush=True)

    comparisons = []
    by_method = {r["method"]: r for r in records}
    for first, second in itertools.combinations(methods, 2):
        difference = by_method[first]["excess_overlap"] - by_method[second]["excess_overlap"]
        se = jackknife_se(loo_by_method[first] - loo_by_method[second])
        comparisons.append({"method_a": first, "method_b": second,
                            "excess_overlap_difference_a_minus_b": difference,
                            "paired_jackknife_se": se,
                            "ci95_low": difference - 1.96 * se,
                            "ci95_high": difference + 1.96 * se})
    write_csv(output / "summary.csv", records)
    write_csv(output / "block_counts.csv", block_records)
    write_csv(output / "paired_differences.csv", comparisons)
    metadata = {"cell": args.cell, "annotations": provenance, "background": str(background),
                "background_sha256": sha256(background), "chip": str(chip),
                "chip_sha256": sha256(chip), "chip_union_intervals": chip_intervals,
                "chip_union_autosomal_bp": chip_bp, "block_dir": str(block_dir),
                "block_sha256": {p.name: sha256(p) for p in sorted(block_dir.glob("*.bed"))},
                "background_snps_outside_blocks": int(total_input - n.sum()),
                "duplicate_background_coordinate_rows_retained": duplicate_coordinates,
                "legacy_validation_passed": args.validate_legacy,
                "bedtools_version": subprocess.check_output(["bedtools", "--version"], text=True).strip()}
    metadata["reference_label"] = args.reference_label or "Historical clustered ENCODE/UCSC"
    if args.reference_manifest:
        manifest = root / args.reference_manifest
        metadata["reference_manifest"] = str(manifest)
        metadata["reference_manifest_sha256"] = sha256(manifest)
    with (output / "provenance.json").open("w") as handle:
        json.dump(metadata, handle, indent=2)
        handle.write("\n")
    plot(records, output, args.cell, methods, args.reference_label)
    print(f"Saved results to {output}", flush=True)


if __name__ == "__main__":
    main()
