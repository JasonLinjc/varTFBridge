#!/usr/bin/env python3
"""Collect 58 matched cFOOT-seq vs FOODIE_FP10 S-LDSC results across 29 blood traits."""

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
    "DNaseFP_matched_FOODIE_FP10L2_0": "DNaseFP_matched_FP10",
}
ERYTH = {"rbc","hgb","hct","mcv","mch","mchc","rdw_cv","ret","ret_p","hlr","hlr_p","irf","mrv","mscv"}
H2_RE = re.compile(r"Total Observed scale h2:\s*([+-]?[0-9.eE+-]+)\s*\(([+-]?[0-9.eE+-]+)\)")


def norm_sf(z: float) -> float:
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def bh_adjust(pvals: list[float]) -> list[float]:
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    qvals = [1.0] * n
    run = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]
        run = min(run, pvals[i] * n / (rank + 1))
        qvals[i] = run
    return qvals


def med(xs: list[float]) -> float:
    s = sorted(xs)
    n = len(s)
    m = n // 2
    return s[m] if n % 2 else 0.5 * (s[m - 1] + s[m])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    args = parser.parse_args()
    root = args.root.resolve()

    with (root / "tasks.tsv").open() as f:
        tasks = list(csv.DictReader(f, delimiter="\t"))
    assert len(tasks) == 58

    base_m5 = sum(
        float((root / "annots" / "DNaseFP_matched_FOODIE_FP10" / f"DNaseFP_matched_FOODIE_FP10.{ch}.l2.M_5_50").read_text().strip().split()[0])
        for ch in range(1, 23)
    )

    rows = []
    for t in tasks:
        rp = Path(t["expected_result"])
        lp = rp.with_suffix(".log")
        assert rp.is_file() and rp.stat().st_size > 0, f"Missing {rp}"
        h2_tot = float("nan")
        if lp.is_file():
            m = H2_RE.search(lp.read_text(errors="replace"))
            if m:
                h2_tot = float(m.group(1))
        with rp.open() as rf:
            for rec in csv.DictReader(rf, delimiter="\t"):
                if rec["Category"] in TARGET_MAP:
                    ps = float(rec["Prop._SNPs"])
                    coef = float(rec["Coefficient"])
                    z = float(rec["Coefficient_z-score"])
                    sd = math.sqrt(max(0.0, ps * (1.0 - ps)))
                    tstar = coef * sd * base_m5 / h2_tot if (h2_tot and h2_tot > 0) else float("nan")
                    rows.append({
                        "model": t["model"],
                        "trait": t["trait"],
                        "lineage": "erythroid14" if t["trait"] in ERYTH else "non_erythroid15",
                        "annotation": TARGET_MAP[rec["Category"]],
                        "Prop_SNPs": ps,
                        "Prop_h2": float(rec["Prop._h2"]),
                        "Enrichment": float(rec["Enrichment"]),
                        "Enrichment_SE": float(rec["Enrichment_std_error"]),
                        "Enrichment_p": float(rec["Enrichment_p"]),
                        "Coefficient_tau": coef,
                        "Coefficient_SE": float(rec["Coefficient_std_error"]),
                        "Coefficient_Z": z,
                        "Coefficient_p_pos": norm_sf(z),
                        "Coefficient_p_two": 2.0 * norm_sf(abs(z)),
                        "tau_star": tstar,
                    })

    groups = defaultdict(list)
    for i, r in enumerate(rows):
        groups[(r["model"], r["annotation"])].append(i)
    for k, idxs in groups.items():
        assert len(idxs) == 29, (k, len(idxs))
        qp = bh_adjust([rows[i]["Coefficient_p_pos"] for i in idxs])
        qe = bh_adjust([rows[i]["Enrichment_p"] for i in idxs])
        for i, a, b in zip(idxs, qp, qe):
            rows[i]["q_pos_BH29"] = a
            rows[i]["q_enr_BH29"] = b

    out_all = root / "matched_sldsc_all_rows.tsv"
    with out_all.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    sums = []
    for (model, ann), idxs in sorted(groups.items()):
        sub = [rows[i] for i in idxs]
        e = [r for r in sub if r["lineage"] == "erythroid14"]
        n = [r for r in sub if r["lineage"] == "non_erythroid15"]
        sums.append({
            "model": model,
            "annotation": ann,
            "all29_Prop_SNPs": round(med([r["Prop_SNPs"] for r in sub]), 6),
            "all29_Prop_h2": round(med([r["Prop_h2"] for r in sub]), 5),
            "all29_med_Enrich": round(med([r["Enrichment"] for r in sub]), 2),
            "all29_med_tau_star": round(med([r["tau_star"] for r in sub]), 3),
            "all29_med_Z": round(med([r["Coefficient_Z"] for r in sub]), 3),
            "all29_Z_gt_1_96": sum(r["Coefficient_Z"] > 1.96 for r in sub),
            "all29_q_pos_lt_0_05": sum(r["q_pos_BH29"] < 0.05 for r in sub),
            "all29_q_enr_lt_0_05": sum(r["q_enr_BH29"] < 0.05 for r in sub),
            "eryth14_med_Enrich": round(med([r["Enrichment"] for r in e]), 2),
            "eryth14_med_tau_star": round(med([r["tau_star"] for r in e]), 3),
            "eryth14_med_Z": round(med([r["Coefficient_Z"] for r in e]), 3),
            "eryth14_Z_gt_1_96": sum(r["Coefficient_Z"] > 1.96 for r in e),
            "noneryth15_med_Enrich": round(med([r["Enrichment"] for r in n]), 2),
            "noneryth15_med_tau_star": round(med([r["tau_star"] for r in n]), 3),
            "noneryth15_med_Z": round(med([r["Coefficient_Z"] for r in n]), 3),
        })

    out_sum = root / "matched_sldsc_summary.tsv"
    with out_sum.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sums[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(sums)

    rec = {"status": "COMPLETE", "tasks": 58, "rows": len(rows), "M_5_50_base": base_m5}
    (root / "COLLECTION_RECEIPT.json").write_text(json.dumps(rec, indent=2) + "\n")
    print("MATCHED_COLLECT_OK", json.dumps(rec), flush=True)


if __name__ == "__main__":
    main()
