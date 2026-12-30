#!/usr/bin/env python3
"""Collect 29-trait 3-partition joint S-LDSC results with one-sided/two-sided BH29 and exact cov contrast."""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
from pathlib import Path

ERYTHROID_14 = {
    "rbc", "hgb", "hct", "mcv", "mch", "mchc", "rdw_cv",
    "mscv", "ret", "ret_p", "irf", "hlr", "hlr_p", "mrv",
}
PARTS = ["FOODIE_only", "Shared_F_D", "DNaseFP_only"]
JOINT_STEM = "joint_3part_FOODIE_DNaseFP_FP10"


def norm_sf(z: float) -> float:
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def bh(pvals: list[float]) -> list[float]:
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [1.0] * n
    cur = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]
        val = min(cur, pvals[i] * n / (rank + 1))
        cur = val
        q[i] = val
    return q


def med(vals: list[float]) -> float:
    return float(statistics.median(vals)) if vals else float("nan")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    args = parser.parse_args()
    root = args.root.resolve()
    prep = json.loads((root / "prep_3part.ok").read_text())
    m_base = float(prep["M_5_50_base"])

    # Compute exact SNP-based M_5_50 sd_j = sqrt(p_j * (1 - p_j)) for tau*
    rdir = root / "results" / JOINT_STEM
    res_files = sorted(rdir.glob(f"*_baseline_plus_{JOINT_STEM}_ldsc.results"))
    assert len(res_files) == 29, len(res_files)

    all_rows = []
    contrast_rows = []

    for rf in res_files:
        trait = rf.name.replace(f"_baseline_plus_{JOINT_STEM}_ldsc.results", "")
        lineage = "erythroid14" if trait in ERYTHROID_14 else "non_erythroid15"
        with rf.open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        assert len(rows) == 100, (trait, len(rows))
        idx_map = {r["Category"].replace("L2_0", ""): i for i, r in enumerate(rows)}
        assert all(p in idx_map for p in PARTS), (trait, list(idx_map.keys())[-5:])

        # Read h2 total from .log
        log_path = rf.with_suffix(".log")
        h2_tot = float("nan")
        if log_path.exists():
            for line in log_path.read_text().splitlines():
                if "Total Observed scale h2:" in line:
                    h2_tot = float(line.split("Total Observed scale h2:")[1].strip().split()[0])
                    break

        # Read coefficient covariance matrix (100x100) from .cov if available
        cov_path = rf.with_suffix(".cov")
        cov_mat = None
        if cov_path.exists():
            cov_mat = [[float(x) for x in line.split()] for line in cov_path.read_text().splitlines() if line.strip()]
            if len(cov_mat) != 100:
                cov_mat = None

        # Extract per-partition rows
        part_tau = {}
        part_se = {}
        part_sd = {}
        for p in PARTS:
            r = rows[idx_map[p]]
            ps = float(r["Prop._SNPs"])
            ph = float(r["Prop._h2"])
            enr = float(r["Enrichment"])
            ese = float(r["Enrichment_std_error"])
            ep = float(r["Enrichment_p"])
            tau = float(r["Coefficient"])
            tse = float(r["Coefficient_std_error"])
            z = float(r["Coefficient_z-score"])
            p_pos = norm_sf(z)
            p_two = 2.0 * norm_sf(abs(z))
            sd_j = math.sqrt(ps * (1.0 - ps))
            tau_star = (tau * m_base / h2_tot * sd_j) if (math.isfinite(h2_tot) and h2_tot > 0) else float("nan")
            part_tau[p] = tau
            part_se[p] = tse
            part_sd[p] = sd_j
            all_rows.append({
                "model": JOINT_STEM, "trait": trait, "lineage": lineage, "annotation": p,
                "Prop_SNPs": ps, "Prop_h2": ph, "Enrichment": enr, "Enrichment_SE": ese,
                "Enrichment_p": ep, "Coefficient_tau": tau, "Coefficient_SE": tse,
                "Coefficient_Z": z, "Coefficient_p_pos": p_pos, "Coefficient_p_two": p_two,
                "tau_star": tau_star, "h2_total": h2_tot,
            })

        # Exact FOODIE_only - DNaseFP_only tau* contrast via .cov
        iF, iD = idx_map["FOODIE_only"], idx_map["DNaseFP_only"]
        scale_F = (m_base / h2_tot * part_sd["FOODIE_only"]) if (math.isfinite(h2_tot) and h2_tot > 0) else float("nan")
        scale_D = (m_base / h2_tot * part_sd["DNaseFP_only"]) if (math.isfinite(h2_tot) and h2_tot > 0) else float("nan")
        diff_ts = scale_F * part_tau["FOODIE_only"] - scale_D * part_tau["DNaseFP_only"]
        if cov_mat is not None and math.isfinite(scale_F) and math.isfinite(scale_D):
            var_diff = (scale_F ** 2) * cov_mat[iF][iF] + (scale_D ** 2) * cov_mat[iD][iD] - 2.0 * scale_F * scale_D * cov_mat[iF][iD]
            se_diff = math.sqrt(max(var_diff, 0.0))
            z_diff = diff_ts / se_diff if se_diff > 0 else float("nan")
            p_diff_two = 2.0 * norm_sf(abs(z_diff)) if math.isfinite(z_diff) else float("nan")
            # Raw tau difference
            var_raw = cov_mat[iF][iF] + cov_mat[iD][iD] - 2.0 * cov_mat[iF][iD]
            se_raw = math.sqrt(max(var_raw, 0.0))
            z_raw = (part_tau["FOODIE_only"] - part_tau["DNaseFP_only"]) / se_raw if se_raw > 0 else float("nan")
            p_raw_two = 2.0 * norm_sf(abs(z_raw)) if math.isfinite(z_raw) else float("nan")
            has_cov = True
        else:
            se_diff = z_diff = p_diff_two = se_raw = z_raw = p_raw_two = float("nan")
            has_cov = False
        contrast_rows.append({
            "trait": trait, "lineage": lineage, "has_cov": has_cov,
            "diff_tau_star_F_minus_D": diff_ts, "diff_tau_star_SE": se_diff,
            "diff_tau_star_Z": z_diff, "diff_tau_star_p_two": p_diff_two,
            "diff_raw_tau_F_minus_D": part_tau["FOODIE_only"] - part_tau["DNaseFP_only"],
            "diff_raw_tau_SE": se_raw, "diff_raw_tau_Z": z_raw, "diff_raw_tau_p_two": p_raw_two,
        })

    # BH29 per partition
    for p in PARTS:
        idxs = [i for i, r in enumerate(all_rows) if r["annotation"] == p]
        qp = bh([all_rows[i]["Coefficient_p_pos"] for i in idxs])
        qt = bh([all_rows[i]["Coefficient_p_two"] for i in idxs])
        qe = bh([all_rows[i]["Enrichment_p"] for i in idxs])
        for i, q1, q2, q3 in zip(idxs, qp, qt, qe):
            all_rows[i]["q_pos_BH29"] = q1
            all_rows[i]["q_two_BH29"] = q2
            all_rows[i]["q_enr_BH29"] = q3

    if all(math.isfinite(r["diff_tau_star_p_two"]) for r in contrast_rows):
        qc = bh([r["diff_tau_star_p_two"] for r in contrast_rows])
        qr = bh([r["diff_raw_tau_p_two"] for r in contrast_rows])
        for r, q1, q2 in zip(contrast_rows, qc, qr):
            r["diff_tau_star_q_two_BH29"] = q1
            r["diff_raw_tau_q_two_BH29"] = q2
    else:
        for r in contrast_rows:
            r["diff_tau_star_q_two_BH29"] = float("nan")
            r["diff_raw_tau_q_two_BH29"] = float("nan")

    # Save all rows
    with (root / "3part_sldsc_all_rows.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(all_rows)

    with (root / "3part_contrast_Fonly_vs_Donly.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(contrast_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(contrast_rows)

    # Summary table
    sum_rows = []
    for p in PARTS:
        sub = [r for r in all_rows if r["annotation"] == p]
        er = [r for r in sub if r["lineage"] == "erythroid14"]
        ne = [r for r in sub if r["lineage"] == "non_erythroid15"]
        sum_rows.append({
            "annotation": p,
            "all29_Prop_SNPs": round(med([r["Prop_SNPs"] for r in sub]), 6),
            "all29_Prop_h2": round(med([r["Prop_h2"] for r in sub]), 5),
            "all29_med_Enrich": round(med([r["Enrichment"] for r in sub]), 2),
            "all29_med_tau_star": round(med([r["tau_star"] for r in sub]), 3),
            "all29_med_Z": round(med([r["Coefficient_Z"] for r in sub]), 3),
            "all29_Z_gt_1_96": sum(1 for r in sub if r["Coefficient_Z"] > 1.96),
            "all29_q_pos_lt_0_05": sum(1 for r in sub if r["q_pos_BH29"] < 0.05),
            "all29_q_two_lt_0_05": sum(1 for r in sub if r["q_two_BH29"] < 0.05),
            "all29_q_enr_lt_0_05": sum(1 for r in sub if r["q_enr_BH29"] < 0.05),
            "eryth14_med_Enrich": round(med([r["Enrichment"] for r in er]), 2),
            "eryth14_med_tau_star": round(med([r["tau_star"] for r in er]), 3),
            "eryth14_med_Z": round(med([r["Coefficient_Z"] for r in er]), 3),
            "eryth14_Z_gt_1_96": sum(1 for r in er if r["Coefficient_Z"] > 1.96),
            "noneryth15_med_Enrich": round(med([r["Enrichment"] for r in ne]), 2),
            "noneryth15_med_tau_star": round(med([r["tau_star"] for r in ne]), 3),
            "noneryth15_med_Z": round(med([r["Coefficient_Z"] for r in ne]), 3),
        })

    with (root / "3part_sldsc_summary.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sum_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(sum_rows)

    receipt = {
        "status": "COMPLETE",
        "tasks": 29,
        "rows": len(all_rows),
        "M_5_50_base": m_base,
        "part_snps": prep["part_snps"],
        "part_M_5_50": prep["part_M_5_50"],
        "cov_present_count": sum(1 for r in contrast_rows if r["has_cov"]),
        "contrast_sig_q_two_0_05": sum(1 for r in contrast_rows if r["diff_tau_star_q_two_BH29"] < 0.05),
    }
    (root / "COLLECTION_RECEIPT.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print("COLLECT_3PART_OK", json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
