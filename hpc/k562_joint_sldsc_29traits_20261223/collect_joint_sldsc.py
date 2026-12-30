#!/usr/bin/env python3
"""Collect 116 joint/conditional K562 S-LDSC results across 29 EUR_CELL_2020 blood traits."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path

TARGET_MAP = {
    "FOODIE260818EXT1020.K562.FOODIE.FP10.hg38L2_0": "FOODIE_FP10",
    "K562METHOD29EXT10.K562.DNaseFP10.hg38L2_0": "DNaseFP_FP10",
    "FOOTTRACK20260907.K562.FootTrack.FP10.hg38L2_0": "cFOOT_FP10",
    "FOODIE260818.K562.FOODIE.FPraw.hg38L2_0": "FOODIE_FPraw",
    "DNASEFP29.K562.DNaseFP.ENCFF771QAQ.hg38L2_0": "DNaseFP_FPraw",
    "FOOTTRACK20260907.K562.FootTrack.FPraw.hg38L2_0": "cFOOT_FPraw",
}

H2_RE = re.compile(r"Total Observed scale h2:\s*([+-]?[0-9.eE+-]+)\s*\(([+-]?[0-9.eE+-]+)\)")


def norm_sf(z: float) -> float:
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def bh_adjust(pvals: list[float]) -> list[float]:
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    qvals = [1.0] * n
    running = 1.0
    for rank in range(n - 1, -1, -1):
        idx = order[rank]
        val = min(running, pvals[idx] * n / (rank + 1))
        running = val
        qvals[idx] = val
    return qvals


def median(xs: list[float]) -> float:
    s = sorted(xs)
    n = len(s)
    mid = n // 2
    return s[mid] if n % 2 else 0.5 * (s[mid - 1] + s[mid])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    args = parser.parse_args()
    root = args.root.resolve()

    with (root / "tasks.tsv").open("r", encoding="utf-8") as f:
        tasks = list(csv.DictReader(f, delimiter="\t"))
    if len(tasks) != 116:
        raise RuntimeError(f"Expected 116 tasks, got {len(tasks)}")

    rows = []
    missing = []
    for t in tasks:
        res_path = Path(t["expected_result"])
        log_path = res_path.with_suffix(".log")
        if not res_path.is_file() or res_path.stat().st_size == 0:
            missing.append(str(res_path))
            continue
        h2_tot = float("nan")
        h2_se = float("nan")
        if log_path.is_file():
            m = H2_RE.search(log_path.read_text(encoding="utf-8", errors="replace"))
            if m:
                h2_tot = float(m.group(1))
                h2_se = float(m.group(2))
        with res_path.open("r", encoding="utf-8") as rf:
            rdict = list(csv.DictReader(rf, delimiter="\t"))
        found = 0
        for rec in rdict:
            cat = rec["Category"]
            if cat in TARGET_MAP:
                found += 1
                prop_snps = float(rec["Prop._SNPs"])
                coef = float(rec["Coefficient"])
                coef_se = float(rec["Coefficient_std_error"])
                coef_z = float(rec["Coefficient_z-score"])
                p_two = 2.0 * norm_sf(abs(coef_z))
                p_pos = norm_sf(coef_z)
                sd_annot = math.sqrt(max(0.0, prop_snps * (1.0 - prop_snps)))
                # Standardized tau* (Gazal et al. 2017): tau * sd(c) / (h2 / M)
                # Using M = 5,961,159? Instead use M_eff = Prop_h2? No, LDSC Coefficient is per-SNP h2:
                # tau* = coef * M_5_50 * sd(c) / h2_tot -> pull M_5_50 from manifest if needed, or store raw tau_star_perM = coef * sd_annot / h2_tot
                rows.append({
                    "model": t["model"],
                    "trait": t["trait"],
                    "annotation": TARGET_MAP[cat],
                    "category": cat,
                    "Prop_SNPs": prop_snps,
                    "Prop_h2": float(rec["Prop._h2"]),
                    "Prop_h2_SE": float(rec["Prop._h2_std_error"]),
                    "Enrichment": float(rec["Enrichment"]),
                    "Enrichment_SE": float(rec["Enrichment_std_error"]),
                    "Enrichment_p": float(rec["Enrichment_p"]),
                    "Coefficient_tau": coef,
                    "Coefficient_SE": coef_se,
                    "Coefficient_Z": coef_z,
                    "Coefficient_p_two_sided": p_two,
                    "Coefficient_p_one_sided_pos": p_pos,
                    "h2_obs_total": h2_tot,
                    "h2_obs_SE": h2_se,
                    "sd_annot": sd_annot,
                    "tau_x_sd_over_h2": (coef * sd_annot / h2_tot) if (h2_tot and h2_tot > 0) else float("nan"),
                })
        if found == 0:
            missing.append(f"NO_TARGET_ROWS:{res_path}")

    if missing:
        raise RuntimeError(f"Missing or incomplete {len(missing)} results: {missing[:5]}")

    # Compute BH-FDR across 29 traits within each (model, annotation)
    groups = defaultdict(list)
    for i, r in enumerate(rows):
        groups[(r["model"], r["annotation"])].append(i)
    for key, idxs in groups.items():
        if len(idxs) != 29:
            raise RuntimeError(f"Group {key} has {len(idxs)} traits, expected 29")
        q_two = bh_adjust([rows[i]["Coefficient_p_two_sided"] for i in idxs])
        q_pos = bh_adjust([rows[i]["Coefficient_p_one_sided_pos"] for i in idxs])
        q_enr = bh_adjust([rows[i]["Enrichment_p"] for i in idxs])
        for i, qt, qp, qe in zip(idxs, q_two, q_pos, q_enr):
            rows[i]["Coefficient_q_BH29_two_sided"] = qt
            rows[i]["Coefficient_q_BH29_one_sided_pos"] = qp
            rows[i]["Enrichment_q_BH29"] = qe

    # Compute Gazal tau* using exact sum of M_5_50 across chr1-22 (base column)
    base_m5 = 0.0
    for chrom in range(1, 23):
        p = root / "annots" / "joint_FP10_3way" / f"joint_FP10_3way.{chrom}.l2.M_5_50"
        base_m5 += float(p.read_text(encoding="utf-8").strip().split()[0])
    for r in rows:
        r["M_5_50_base"] = base_m5
        r["tau_star_M5_50"] = (r["tau_x_sd_over_h2"] * base_m5) if math.isfinite(r["tau_x_sd_over_h2"]) else float("nan")

    # Save full row table
    out_all = root / "joint_sldsc_all_rows.tsv"
    cols = list(rows[0].keys())
    with out_all.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    # Summary by (model, annotation)
    sum_rows = []
    for (model, annot), idxs in sorted(groups.items()):
        sub = [rows[i] for i in idxs]
        zs = [r["Coefficient_Z"] for r in sub]
        ts = [r["tau_star_M5_50"] for r in sub if math.isfinite(r["tau_star_M5_50"])]
        es = [r["Enrichment"] for r in sub]
        ph2 = [r["Prop_h2"] for r in sub]
        sum_rows.append({
            "model": model,
            "annotation": annot,
            "n_traits": len(sub),
            "median_Prop_SNPs": round(median([r["Prop_SNPs"] for r in sub]), 6),
            "median_Prop_h2": round(median(ph2), 5),
            "median_Enrichment": round(median(es), 3),
            "median_tau_star": round(median(ts), 4) if ts else "NA",
            "median_coef_Z": round(median(zs), 3),
            "n_Z_gt_1_96": sum(z > 1.96 for z in zs),
            "n_Z_lt_neg1_96": sum(z < -1.96 for z in zs),
            "n_coef_q_pos_lt_0_05": sum(r["Coefficient_q_BH29_one_sided_pos"] < 0.05 for r in sub),
            "n_coef_q_two_lt_0_05": sum(r["Coefficient_q_BH29_two_sided"] < 0.05 for r in sub),
            "n_enr_q_lt_0_05": sum(r["Enrichment_q_BH29"] < 0.05 for r in sub),
            "median_coef_p_one_sided_pos": round(median([r["Coefficient_p_one_sided_pos"] for r in sub]), 6),
            "median_coef_p_two_sided": round(median([r["Coefficient_p_two_sided"] for r in sub]), 6),
        })

    out_sum = root / "joint_sldsc_summary.tsv"
    with out_sum.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sum_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(sum_rows)

    receipt = {
        "expected_results": 116,
        "collected_results": len(tasks),
        "total_target_rows": len(rows),
        "M_5_50_base": base_m5,
        "summary_tsv": str(out_sum),
        "all_rows_tsv": str(out_all),
        "status": "COMPLETE",
    }
    (root / "COLLECTION_RECEIPT.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print("COLLECT_OK", json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
