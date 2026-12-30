#!/usr/bin/env python3
"""Compare K562 cFOOT, new FOODIE, and optional DNase footprints, all 29 traits."""

import argparse
import csv
import json
import math
import statistics
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


GROUPS = {
    "Erythroid / reticulocyte": [
        "rbc", "hgb", "hct", "mcv", "mch", "mchc", "rdw_cv", "mrv",
        "ret", "ret_p", "irf", "hlr", "hlr_p", "mscv",
    ],
    "Platelet": ["plt", "mpv", "pct", "pdw"],
    "White-cell": [
        "wbc", "lym", "lym_p", "mono", "mono_p", "neut", "neut_p",
        "eo", "eo_p", "baso", "baso_p",
    ],
}
TRAITS = [t for group in GROUPS.values() for t in group]
NUMERIC = [
    "Prop._SNPs", "Prop._h2", "Prop._h2_std_error", "Enrichment",
    "Enrichment_std_error", "Enrichment_p", "Coefficient",
    "Coefficient_std_error", "Coefficient_z-score",
]
COLORS = {"cFOOT": "#0072B2", "New FOODIE": "#D55E00", "DNase FP": "#009E73"}
MARKERS = {"cFOOT": "o", "New FOODIE": "s", "DNase FP": "^"}
KEYS = {"cFOOT": "cFOOT", "New FOODIE": "FOODIE", "DNase FP": "DNaseFP"}


def load(path, method, annotation_map=None):
    if annotation_map is None:
        annotation_map = {"FPraw": "FPraw", "FP10": "FP10"}
    with path.open() as handle:
        rows = [r for r in csv.DictReader(handle, delimiter="\t")
                if r["cell"] == "K562" and r["annotation"] in annotation_map]
    for r in rows:
        r["method"] = method
        r["source_annotation"] = r["annotation"]
        r["source_table"] = str(path)
        r["annotation"] = annotation_map[r["annotation"]]
        for col in NUMERIC:
            r[col] = float(r[col])
            if not math.isfinite(r[col]):
                raise ValueError((path, r["trait"], col, "nonfinite"))
        if abs(r["Enrichment"] * r["Prop._SNPs"] - r["Prop._h2"]) > 1e-8:
            raise ValueError("Inconsistent enrichment/h2: " + str(path))
        if not 0 <= r["Enrichment_p"] <= 1:
            raise ValueError((path, r["trait"], "Invalid enrichment p-value"))
        if r["Enrichment_std_error"] < 0 or r["Prop._h2_std_error"] < 0:
            raise ValueError((path, r["trait"], "Negative standard error"))
    for annotation in annotation_map.values():
        group = [r for r in rows if r["annotation"] == annotation]
        if len(group) != 29 or {r["trait"] for r in group} != set(TRAITS):
            raise ValueError((path, annotation, "Expected full, unique 29-trait panel"))
        if len({r["Prop._SNPs"] for r in group}) != 1:
            raise ValueError((path, annotation, "Inconsistent annotation SNP coverage"))
        ordered = sorted(group, key=lambda r: r["Enrichment_p"])
        q = 1.0
        for i in range(28, -1, -1):
            q = min(q, ordered[i]["Enrichment_p"] * 29 / (i + 1))
            ordered[i]["Enrichment_q_BH29"] = q
    return rows


def write_tsv(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def plot(rows, annotation, output, methods):
    fig, axes = plt.subplots(1, 2, figsize=(13, 12), sharey=True)
    lookup = {(r["method"], r["trait"]): r for r in rows
              if r["annotation"] == annotation}
    specs = [
        ("Enrichment", "Enrichment_std_error", 1, "Heritability enrichment (fold)", 1),
        ("Prop._h2", "Prop._h2_std_error", 100, "Estimated heritability in annotation (%)", 0),
    ]
    for ax, (value, se, factor, xlabel, null) in zip(axes, specs):
        start = 0
        for group_index, (name, traits) in enumerate(GROUPS.items()):
            if group_index % 2 == 0:
                ax.axhspan(start - .5, start + len(traits) - .5, color="#F3F5F7", zorder=0)
            if start:
                ax.axhline(start - .5, color="#BBC3CC", lw=.8)
            start += len(traits)
        bounds = [null]
        for method_index, method in enumerate(methods):
            offset = (method_index - (len(methods) - 1) / 2) * .24
            marker = MARKERS[method]
            for i, trait in enumerate(TRAITS):
                r = lookup[method, trait]
                estimate, error = r[value] * factor, r[se] * factor
                significant = r["Enrichment_q_BH29"] < .05 and r["Enrichment"] > 1
                ax.errorbar(estimate, i + offset, xerr=error, fmt=marker,
                            ms=4.8, color=COLORS[method], ecolor=COLORS[method],
                            mfc=COLORS[method] if significant else "white",
                            mew=1.1, elinewidth=1.2, capsize=2, zorder=3)
                bounds.extend([estimate - error, estimate + error])
        low, high = min(bounds), max(bounds)
        padding = (high - low) * .06
        ax.set_xlim(low - padding, high + padding)
        ax.axvline(null, color="#68727D", lw=1, linestyle="--")
        ax.set_xlabel(xlabel, fontsize=11, labelpad=9)
        ax.grid(axis="x", alpha=.17)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(axis="x", labelsize=9)
    axes[0].set_yticks(range(29), [t.upper().replace("_P", " %").replace("RDW_CV", "RDW-CV")
                                 for t in TRAITS], fontsize=9)
    axes[0].set_ylim(28.6, -.7)
    axes[1].tick_params(axis="y", left=False)
    label = "original footprints" if annotation == "FPraw" else "footprints extended ±10 bp"
    fig.suptitle("K562 " + " vs ".join(methods) + " — " + label, fontsize=14, y=.98)
    handles = [Line2D([0], [0], color=COLORS[m], marker=MARKERS[m], lw=1.2, label=m)
               for m in methods]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, .954),
               ncol=len(methods), frameon=False, fontsize=11)
    coverage = " | ".join(
        f"{m} {lookup[m, TRAITS[0]]['Prop._SNPs'] * 100:.4f}%" for m in methods)
    fig.text(.5, .908, "Annotated SNPs: " + coverage,
             ha="center", fontsize=10, color="#414954")
    fig.text(.5, .025,
             "29 EUR_CELL_2020 traits · N=408,112 · hg38 baselineLD v2.2\n"
             "Whiskers: ±1 SE. Filled markers: enrichment BH-FDR <0.05 within each 29-trait series.\n"
             "Separate baseline-adjusted regressions; significance does not test differences between methods.",
             ha="center", va="bottom", fontsize=9, linespacing=1.6, color="#414954")
    fig.subplots_adjust(top=.885, bottom=.15, left=.085, right=.985, wspace=.13)
    for extension in ("png", "pdf", "svg"):
        fig.savefig(str(output) + "." + extension, dpi=160, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cfoot", type=Path, required=True)
    parser.add_argument("--foodie", type=Path, required=True)
    parser.add_argument("--dnase-raw", type=Path, help="Table containing DNaseFP")
    parser.add_argument("--dnase-fp10", type=Path, help="Table containing DNaseFP10")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    if bool(args.dnase_raw) != bool(args.dnase_fp10):
        parser.error("Supply both --dnase-raw and --dnase-fp10, or neither")
    rows = load(args.cfoot, "cFOOT") + load(args.foodie, "New FOODIE")
    methods = ["cFOOT", "New FOODIE"]
    prefix = "K562_cFOOT_vs_new_FOODIE_"
    if args.dnase_raw:
        rows += load(args.dnase_raw, "DNase FP", {"DNaseFP": "FPraw"})
        rows += load(args.dnase_fp10, "DNase FP", {"DNaseFP10": "FP10"})
        methods.append("DNase FP")
        prefix = "K562_cFOOT_new_FOODIE_DNaseFP_"
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.output_dir / "matched_29traits.tsv", rows)
    summaries, group_summaries, comparisons = [], [], []
    for annotation in ("FPraw", "FP10"):
        for method in methods:
            rr = [r for r in rows if r["method"] == method and r["annotation"] == annotation]
            summaries.append({
                "method": method, "annotation": annotation, "traits": len(rr),
                "annotated_SNPs_percent": rr[0]["Prop._SNPs"] * 100,
                "median_enrichment": statistics.median(r["Enrichment"] for r in rr),
                "median_h2_percent": statistics.median(r["Prop._h2"] for r in rr) * 100,
                "nominal_positive": sum(r["Enrichment_p"] < .05 and r["Enrichment"] > 1 for r in rr),
                "BH_FDR29_positive": sum(r["Enrichment_q_BH29"] < .05 and r["Enrichment"] > 1 for r in rr),
                "Bonferroni29_positive": sum(r["Enrichment_p"] < .05 / 29 and r["Enrichment"] > 1 for r in rr),
            })
            for name, traits in GROUPS.items():
                subset = [r for r in rr if r["trait"] in traits]
                group_summaries.append({"method": method, "annotation": annotation,
                    "trait_group": name, "n": len(subset),
                    "median_enrichment": statistics.median(r["Enrichment"] for r in subset),
                    "BH_FDR29_positive": sum(r["Enrichment_q_BH29"] < .05 and r["Enrichment"] > 1 for r in subset)})
        lookup = {(r["method"], r["trait"]): r for r in rows if r["annotation"] == annotation}
        for trait in TRAITS:
            comparison = {"annotation": annotation, "trait": trait}
            for method in methods:
                r, key = lookup[method, trait], KEYS[method]
                comparison.update({key + "_enrichment": r["Enrichment"],
                                   key + "_h2_percent": r["Prop._h2"] * 100,
                                   key + "_q": r["Enrichment_q_BH29"]})
            comparisons.append(comparison)
        plot(rows, annotation, args.output_dir / (prefix + annotation), methods)
    write_tsv(args.output_dir / "summary.tsv", summaries)
    write_tsv(args.output_dir / "trait_group_summary.tsv", group_summaries)
    write_tsv(args.output_dir / "trait_comparison.tsv", comparisons)
    print(json.dumps(summaries, indent=2))
    print(json.dumps(group_summaries, indent=2))
    for annotation in ("FPraw", "FP10"):
        rr = [r for r in comparisons if r["annotation"] == annotation]
        print(annotation, "FOODIE higher E:", sum(r["FOODIE_enrichment"] > r["cFOOT_enrichment"] for r in rr),
              "cFOOT higher h2:", sum(r["cFOOT_h2_percent"] > r["FOODIE_h2_percent"] for r in rr))


if __name__ == "__main__":
    main()
