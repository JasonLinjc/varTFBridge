#!/usr/bin/env python3
"""Build the unified-LD manuscript supplement from frozen audit summaries."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np


PANELS = {
    "blood29_bolt": "Blood-cell traits (BOLT)",
    "other28_regenie": "Other traits (REGENIE)",
    "biochemical28_regenie": "Biochemical traits (REGENIE)",
}
COLORS = {"legacy": "#8B97A5", "unified": "#117680"}
CASE_NOTES = {
    "rs144204502": "Retain as a main computational case. The MCV sensitivity result is scoped to the MAC-filtered searches. Preserve the TK1/AFMID and TF-family alternatives.",
    "rs10133795": "Retain as a main computational case. The MRV FINEMAP sensitivity result and the GCTB convergence warning retain their original scope. HOMEZ/RNF212B remain competing targets.",
    "rs187500777": "Retain as the published functional anchor at HK1. The RC/RP genetic evidence and the MCV numerical and saturation flags retain their trait-specific scope.",
    "rs34651": "Retain as an AI-context sensitivity example. The RBCDW genetic sensitivity result and the AI direction discordance retain their original scope.",
    "rs529511141": "Retain as a genetic-QC example. RC has basic-screen evidence only. Preserve the separate MCH/MCV sensitivity concerns.",
}


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def count_cap(rows, version):
    masses = [row[f"{version}_cap_mass"] for row in rows]
    if any(not mass for mass in masses):
        raise ValueError(f"Missing FINEMAP posterior mass for {version} LD")
    return sum(float(mass) >= 0.9 for mass in masses)


def main(audit, representatives, out):
    results = read(audit / "final_locus_ld_comparison_20261113.tsv")
    flags = read(audit / "final_review_flags_20261113.tsv")
    overlay = read(audit / "final_candidate_bolt_overlay_20261113.tsv")
    cases = read(representatives)
    examples = json.loads((out / "example_source_records.json").read_text())
    assert len(results) == 500 and len({(r["index"], r["method"]) for r in results}) == 500
    assert all(r["execution"] == "verified" for r in results)
    assert len(overlay) == 210 and len({r["index"] for r in flags}) == 30
    coverage = {row["variant_key"]: row for row in overlay}
    assert len(coverage) == 210 and len(cases) == len(CASE_NOTES) == 5
    assert sum(r["bolt_status"] == "exact_variant_match" for r in overlay) == 1

    stats = []
    for key in (*PANELS, "all"):
        part = [r for r in results if key == "all" or r["panel"] == key]
        flagged = [r for r in flags if key == "all" or r["panel"] == key]
        susie = [r for r in part if r["method"] == "susie"]
        fm = [r for r in part if r["method"] == "finemap"]
        assert len(susie) == len(fm)
        stats.append(dict(
            cohort=PANELS.get(key, "All benchmark regions"),
            regions=len(fm),
            susie_old_converged=sum(r["old_converged"] == "True" for r in susie),
            susie_new_converged=sum(r["new_converged"] == "True" for r in susie),
            finemap_old_search_converged=sum(r["old_converged"] == "True" for r in fm),
            finemap_new_search_converged=sum(r["new_converged"] == "True" for r in fm),
            finemap_old_cap_mass_ge_0_9=count_cap(fm, "old"),
            finemap_new_cap_mass_ge_0_9=count_cap(fm, "new"),
            susie_lead_replaced=sum(r["method"] == "susie" and r["review_flags"] == "lead_replaced" for r in flagged),
            finemap_lead_replaced=sum(r["method"] == "finemap" and r["review_flags"] == "lead_replaced" for r in flagged),
            retained_candidate_low_CS_overlap=sum("Jaccard" in r["review_flags"] for r in flagged),
            unique_flagged_regions=len({r["index"] for r in flagged}),
        ))
    write(out / "Supplementary_Table_2_benchmark.tsv", stats)

    case_rows = []
    for c in cases:
        b = coverage[c["variant_key"]]
        assert b["bolt_status"] == "outside_matched_benchmark_windows"
        case_rows.append(dict(
            rsid=c["rsid"], hg38_variant=c["variant_key"], selected_regenie_trait=c["selected_trait"],
            manuscript_role=c["manuscript_role"], frozen_regenie_pip=b["frozen_regenie_pip"],
            previous_review_pip_min=c["selected_audit_pip_min"],
            previous_review_pip_max=c["selected_audit_pip_max"],
            frozen_genetic_qc=b["frozen_regenie_review"], regenie_region=b["regenie_loci"],
            original_regenie_ld="hg38 UKB 25K EUR, mean-imputed signed dosage Gram",
            matched_bolt_benchmark_coverage=b["bolt_status"], interpretation=CASE_NOTES[c["rsid"]],
        ))
    write(out / "Supplementary_Table_3_manuscript_cases.tsv", case_rows)

    values = []
    for example in examples.values():
        for version in COLORS:
            x = example[version]
            for snp, v in x["variants"].items():
                values.append(dict(locus=example["locus_id"], ld=version, rsid=snp,
                                   hg38_position=v["position"], allele1=v["allele1"], allele2=v["allele2"],
                                   marginal_pip=v["pip"], tied_regional_maximum=snp in x["top_snps"],
                                   map_k=x["map_k"], map_k_posterior=x["map_mass"],
                                   k10_posterior=x["cap_mass"], map_k_cs=",".join(v["credible_sets"])))
    write(out / "Supplementary_Figure_1_source_data.tsv", values)
    draw(out, stats[-1], examples)


def draw(out, total, examples):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(7.35, 5.25), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[0.9, 1.05], width_ratios=[1.04, 1])
    ax = fig.add_subplot(grid[0, :])
    y = np.array([1, 0])
    for branch, offset in (("legacy", .16), ("unified", -.16)):
        suffix = "old" if branch == "legacy" else "new"
        vals = [250-total[f"susie_{suffix}_converged"], total[f"finemap_{suffix}_cap_mass_ge_0_9"]]
        rect = ax.barh(y+offset, vals, height=.26, color=COLORS[branch],
                       label="Legacy LD" if branch == "legacy" else "Unified LD")
        ax.bar_label(rect, labels=[str(v) for v in vals], padding=4, fontsize=8)
    ax.set(yticks=y, yticklabels=["SuSiE nonconvergence", "FINEMAP cap saturation"],
           xlim=(0, 78), xlabel="Regions (out of 250 per method)")
    ax.legend(loc="upper right", frameon=False, ncol=2)
    ax.grid(axis="x", alpha=.17)
    ax.set_axisbelow(True)
    ax.set_title("a   Benchmark quality-control outcomes", loc="left", fontweight="bold", pad=8)

    ax = fig.add_subplot(grid[1, 0])
    rdw = examples["241"]
    snps = ("rs36701", "rs36713", "rs35897671")
    x = np.arange(len(snps))
    for branch, offset in (("legacy", -.17), ("unified", .17)):
        vals = [rdw[branch]["variants"][s]["pip"] for s in snps]
        rect = ax.bar(x+offset, vals, width=.30, color=COLORS[branch])
        labels = [f"{v:.3f}" if v >= .01 else (f"{v:.1e}" if v else "0") for v in vals]
        ax.bar_label(rect, labels=labels, padding=2, fontsize=7.2, rotation=0)
    ax.set(xticks=x, xticklabels=snps, ylabel="FINEMAP PIP", ylim=(0, 1.16))
    ax.grid(axis="y", alpha=.17)
    ax.set_axisbelow(True)
    ax.set_title("b   RDW candidate ranking", loc="left", fontweight="bold", pad=8)

    ax = fig.add_subplot(grid[1, 1])
    mcv = examples["181"]
    snps = ("rs2908522", "rs17585887", "rs17585915")
    for i, branch in enumerate(COLORS):
        case = mcv[branch]
        members, = [v for v in case["credible_sets"].values() if "rs2908522" in v]
        for k, snp in enumerate(snps):
            yes = snp in members
            ax.add_patch(Rectangle((i-.31, k-.31), .62, .62, lw=.6,
                                   facecolor=COLORS[branch] if yes else "#F2F4F6",
                                   edgecolor=COLORS[branch] if yes else "#D9DEE3"))
            ax.text(i, k, "In set" if yes else "–", ha="center", va="center",
                    color="white" if yes and branch == "unified" else "#17232D", fontsize=7.5)
    ax.set(xticks=[0, 1], xticklabels=["Legacy LD\nMAP k = 9", "Unified LD\nMAP k = 8"],
           yticks=range(3), yticklabels=snps, ylim=(2.5, -.64), xlim=(-.5, 1.5))
    ax.tick_params(length=0)
    ax.spines[["left", "bottom"]].set_visible(False)
    ax.set_title("c   MCV credible set", loc="left", fontweight="bold", pad=8)
    ax.set_xlabel("rs2908522 PIP: 1.000 → 0.989\nCredible-set Jaccard: 0.33", labelpad=6)
    fig.savefig(out / "Supplementary_Figure_1_unified_LD.pdf")
    fig.savefig(out / "Supplementary_Figure_1_unified_LD.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("audit", type=Path)
    parser.add_argument("representatives", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    main(args.audit, args.representatives, args.out)
