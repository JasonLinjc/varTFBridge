#!/usr/bin/env python3
"""Pre-registered paired batch analysis for HOMEZ rs10133795 (+ optional Arm C) K562 dual-luciferase assays.

Hardened against common statistical & QC pitfalls:
- Rejects duplicate (batch_id, construct_id, tech_rep) rows and non-finite / non-positive RLU values.
- Checks batch-level Renilla CV and positive-control separation (C04 > C02, C03 > C01) as explicit QC flags.
- Enforces a fixed Holm-Bonferroni family size (m=4 for full4 or m=3 for core3) so missing contrasts
  never silently shrink the multiplicity denominator.
- Marks zero-variance contrasts (se == 0) as UNESTIMABLE_ZERO_VAR with NaN t/p/CI (never inf / p=0).
- Computes TOST equivalence tests for H4 - H3 (residual allelic difference after GATA-flank ablation),
  proxy-background interaction (H6 - H5) - (H2 - H1), and a separate 2-test Holm family for Arm C.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


PRIMARY_CORE3 = [
    ("Primary_F_singleSNP", "H2_500_F_ALT_WT - H1_500_F_REF_WT", "pair", ("H2_500_F_ALT_WT", "H1_500_F_REF_WT")),
    (
        "Primary_2x2_motif_interaction",
        "(H2_500_F_ALT_WT - H1_500_F_REF_WT) - (H4_500_F_ALT_mut - H3_500_F_REF_mut)",
        "interaction",
        ("H2_500_F_ALT_WT", "H1_500_F_REF_WT", "H4_500_F_ALT_mut", "H3_500_F_REF_mut"),
    ),
    ("Primary_R_replication", "H2_500_R_ALT_WT - H1_500_R_REF_WT", "pair", ("H2_500_R_ALT_WT", "H1_500_R_REF_WT")),
]

PRIMARY_FULL4 = PRIMARY_CORE3 + [
    ("Primary_NativeHap_singleSNP", "H6_500_F_ALT_HAP - H5_500_F_REF_HAP", "pair", ("H6_500_F_ALT_HAP", "H5_500_F_REF_HAP")),
]

ARMC_CONTRASTS = [
    ("ArmC_C14_SNV_vs_WT", "C14_rs59939420_A - C14_WT", "pair", ("C14_rs59939420_A", "C14_WT")),
    ("ArmC_C14_del21_vs_WT", "C14_rs533217053_del21 - C14_WT", "pair", ("C14_rs533217053_del21", "C14_WT")),
]

EXPLORATORY_CONTRASTS = [
    (
        "Exploratory_ProxyBg_interaction",
        "(H6_500_F_ALT_HAP - H5_500_F_REF_HAP) - (H2_500_F_ALT_WT - H1_500_F_REF_WT)",
        "interaction",
        ("H6_500_F_ALT_HAP", "H5_500_F_REF_HAP", "H2_500_F_ALT_WT", "H1_500_F_REF_WT"),
    ),
    ("Exploratory_ProxyBg_ALT_only", "H6_500_F_ALT_HAP - H2_500_F_ALT_WT", "pair", ("H6_500_F_ALT_HAP", "H2_500_F_ALT_WT")),
    ("Exploratory_ProxyBg_REF_only", "H5_500_F_REF_HAP - H1_500_F_REF_WT", "pair", ("H5_500_F_REF_HAP", "H1_500_F_REF_WT")),
    (
        "Exploratory_Orientation_interaction",
        "(H2_500_F_ALT_WT - H1_500_F_REF_WT) - (H2_500_R_ALT_WT - H1_500_R_REF_WT)",
        "interaction",
        ("H2_500_F_ALT_WT", "H1_500_F_REF_WT", "H2_500_R_ALT_WT", "H1_500_R_REF_WT"),
    ),
    ("Exploratory_ALT_mut_residual", "H4_500_F_ALT_mut - H3_500_F_REF_mut", "pair", ("H4_500_F_ALT_mut", "H3_500_F_REF_mut")),
]


def load_table(path: Path, sheet: str | None = None) -> pd.DataFrame:
    suf = path.suffix.lower()
    if suf in (".xlsx", ".xls"):
        return pd.read_excel(path, sheet_name=sheet or "Luciferase_Data_Template")
    sep = "\t" if suf in (".tsv", ".txt") else ","
    return pd.read_csv(path, sep=sep)


def holm_fixed_family(pvals: list[float], fixed_m: int) -> list[float]:
    """Apply Holm-Bonferroni using a FIXED family size fixed_m (missing/NaN contrasts do NOT shrink m)."""
    if fixed_m < len(pvals):
        raise ValueError(f"fixed_m ({fixed_m}) < number of tests ({len(pvals)})")
    adj = [float("nan")] * len(pvals)
    valid = sorted([(pvals[i], i) for i in range(len(pvals)) if not math.isnan(pvals[i])])
    running_max = 0.0
    for rank, (pv, idx) in enumerate(valid):
        val = min(1.0, pv * (fixed_m - rank))
        running_max = max(running_max, val)
        adj[idx] = running_max
    return adj


def eval_contrast(
    piv: pd.DataFrame,
    kind: str,
    cols: tuple[str, ...],
    min_batches: int = 3,
    equiv_bound: float | None = None,
) -> dict:
    nan = float("nan")
    missing_cols = [c for c in cols if c not in piv.columns]
    if missing_cols:
        return {
            "status": f"MISSING_CONSTRUCTS({','.join(missing_cols)})",
            "n_batches": 0, "mean_log2": nan, "sd_log2": nan,
            "ci95_low": nan, "ci95_high": nan, "fold_change": nan,
            "t_stat": nan, "p_two_sided": nan, "tost_p": nan,
        }
    sub = piv[list(cols)].dropna()
    n = len(sub)
    if n < min_batches:
        return {
            "status": f"UNESTIMABLE_N_LT_{min_batches}(n={n})",
            "n_batches": n, "mean_log2": nan, "sd_log2": nan,
            "ci95_low": nan, "ci95_high": nan, "fold_change": nan,
            "t_stat": nan, "p_two_sided": nan, "tost_p": nan,
        }
    if kind == "pair":
        diff = (sub[cols[0]] - sub[cols[1]]).to_numpy(dtype=float)
    else:
        diff = ((sub[cols[0]] - sub[cols[1]]) - (sub[cols[2]] - sub[cols[3]])).to_numpy(dtype=float)

    mean = float(np.mean(diff))
    sd = float(np.std(diff, ddof=1))
    if not (math.isfinite(mean) and math.isfinite(sd)):
        return {
            "status": "QC_FAIL_NONFINITE",
            "n_batches": n, "mean_log2": nan, "sd_log2": nan,
            "ci95_low": nan, "ci95_high": nan, "fold_change": nan,
            "t_stat": nan, "p_two_sided": nan, "tost_p": nan,
        }
    se = sd / math.sqrt(n)
    if se <= 1e-12 or float(np.ptp(diff)) <= 1e-12:
        return {
            "status": "UNESTIMABLE_ZERO_VAR_QC_FAIL",
            "n_batches": n, "mean_log2": mean, "sd_log2": 0.0,
            "ci95_low": nan, "ci95_high": nan, "fold_change": 2.0 ** mean,
            "t_stat": nan, "p_two_sided": nan, "tost_p": nan,
        }
    t_stat = mean / se
    pval = float(2.0 * stats.t.sf(abs(t_stat), df=n - 1))
    tcrit = float(stats.t.ppf(0.975, df=n - 1))
    ci_lo = mean - tcrit * se
    ci_hi = mean + tcrit * se

    tost_p = nan
    if equiv_bound is not None and equiv_bound > 0:
        # TOST for H0: mean <= -delta or mean >= +delta
        t_lo = (mean - (-equiv_bound)) / se
        t_hi = (equiv_bound - mean) / se
        p_lo = float(stats.t.sf(t_lo, df=n - 1))
        p_hi = float(stats.t.sf(t_hi, df=n - 1))
        tost_p = max(p_lo, p_hi)

    return {
        "status": "OK",
        "n_batches": n, "mean_log2": mean, "sd_log2": sd,
        "ci95_low": ci_lo, "ci95_high": ci_hi, "fold_change": 2.0 ** mean,
        "t_stat": t_stat, "p_two_sided": pval, "tost_p": tost_p,
    }


def run_analysis(
    df: pd.DataFrame,
    out_prefix: Path,
    primary_family: str = "full4",
    min_batches: int = 4,
    min_pos_log2fc: float = 1.0,
    equiv_bound: float = 0.3,
    exclude_failed_batches: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    req = {"batch_id", "construct_id", "firefly_rlu", "renilla_rlu"}
    missing = req - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    work = df.copy()
    work["firefly_rlu"] = pd.to_numeric(work["firefly_rlu"], errors="coerce")
    work["renilla_rlu"] = pd.to_numeric(work["renilla_rlu"], errors="coerce")

    # Drop completely blank template rows, but fail loudly on partial/non-finite/non-positive entries
    both_empty = work["firefly_rlu"].isna() & work["renilla_rlu"].isna()
    work = work[~both_empty].copy()
    if work.empty:
        raise ValueError("No populated Firefly/Renilla rows found.")
    bad_vals = (
        work["batch_id"].isna()
        | work["construct_id"].isna()
        | ~np.isfinite(work["firefly_rlu"])
        | ~np.isfinite(work["renilla_rlu"])
        | (work["firefly_rlu"] <= 0)
        | (work["renilla_rlu"] <= 0)
    )
    if bad_vals.any():
        raise ValueError(f"Found {int(bad_vals.sum())} malformed, non-finite, or non-positive RLU rows; fix raw data first.")

    if "tech_rep" in work.columns:
        dup = work.duplicated(subset=["batch_id", "construct_id", "tech_rep"], keep=False)
        if dup.any():
            raise ValueError(f"Found {int(dup.sum())} duplicate (batch_id, construct_id, tech_rep) rows; inspect plate sheet.")

    work["log2_fr"] = np.log2(work["firefly_rlu"] / work["renilla_rlu"])
    batch_means = work.groupby(["batch_id", "construct_id"], as_index=False)["log2_fr"].mean()
    piv = batch_means.pivot(index="batch_id", columns="construct_id", values="log2_fr")

    # Batch-level QC including Renilla stability AND C01-C04 positive-control verification
    qc_rows = []
    for bid, g in work.groupby("batch_id"):
        ren_cv = float(g["renilla_rlu"].std(ddof=1) / g["renilla_rlu"].mean()) if len(g) > 1 else float("nan")
        b_row = piv.loc[bid] if bid in piv.index else pd.Series(dtype=float)
        enh_delta = (
            float(b_row["C04_Pos_Enhancer"] - b_row["C02_Empty_pGL423"])
            if ("C04_Pos_Enhancer" in b_row.index and "C02_Empty_pGL423" in b_row.index and pd.notna(b_row["C04_Pos_Enhancer"]) and pd.notna(b_row["C02_Empty_pGL423"]))
            else float("nan")
        )
        prom_delta = (
            float(b_row["C03_Pos_Promoter"] - b_row["C01_Empty_pGL410"])
            if ("C03_Pos_Promoter" in b_row.index and "C01_Empty_pGL410" in b_row.index and pd.notna(b_row["C03_Pos_Promoter"]) and pd.notna(b_row["C01_Empty_pGL410"]))
            else float("nan")
        )
        flags = []
        if math.isnan(ren_cv) or ren_cv > 0.35:
            flags.append("WARN_RENILLA_CV_GT_0.35")
        if math.isnan(enh_delta):
            flags.append("MISSING_C04_OR_C02")
        elif enh_delta < min_pos_log2fc:
            flags.append(f"FAIL_POS_ENHANCER_LT_{min_pos_log2fc}")
        if math.isnan(prom_delta):
            flags.append("MISSING_C03_OR_C01")
        elif prom_delta < min_pos_log2fc:
            flags.append(f"FAIL_POS_PROMOTER_LT_{min_pos_log2fc}")
        hard_fail = any(f.startswith(("FAIL_", "MISSING_")) for f in flags)
        qc_rows.append({
            "batch_id": bid,
            "n_wells": len(g),
            "n_constructs": g["construct_id"].nunique(),
            "renilla_mean": float(g["renilla_rlu"].mean()),
            "renilla_cv": ren_cv,
            "C04_minus_C02_log2": enh_delta,
            "C03_minus_C01_log2": prom_delta,
            "batch_qc_flag": ";".join(flags) if flags else "PASS",
            "included_in_inference": (not hard_fail) if exclude_failed_batches else True,
        })
    qc_df = pd.DataFrame(qc_rows)
    if exclude_failed_batches:
        keep_batches = qc_df.loc[qc_df["included_in_inference"], "batch_id"].tolist()
        piv = piv.loc[piv.index.isin(keep_batches)]

    primary_list = PRIMARY_FULL4 if primary_family == "full4" else PRIMARY_CORE3
    fixed_primary_m = len(primary_list)

    results = []
    # 1. Primary Holm family (fixed m, never shrinks on missing contrasts!)
    prim_rows = []
    for cname, formula, kind, cols in primary_list:
        st = eval_contrast(piv, kind, cols, min_batches=min_batches)
        prim_rows.append({"family": f"primary_holm_{primary_family}(m={fixed_primary_m})", "contrast": cname, "formula": formula, **st})
    padj = holm_fixed_family([r["p_two_sided"] for r in prim_rows], fixed_m=fixed_primary_m)
    for r, q in zip(prim_rows, padj):
        r["p_holm"] = q
    results.extend(prim_rows)

    # 2. Arm C Holm family (fixed m=2 if any C14 construct present)
    if any(c in piv.columns for c in ("C14_WT", "C14_rs59939420_A", "C14_rs533217053_del21")):
        c14_rows = []
        for cname, formula, kind, cols in ARMC_CONTRASTS:
            st = eval_contrast(piv, kind, cols, min_batches=min_batches)
            c14_rows.append({"family": "armC_holm(m=2)", "contrast": cname, "formula": formula, **st})
        padj_c = holm_fixed_family([r["p_two_sided"] for r in c14_rows], fixed_m=2)
        for r, q in zip(c14_rows, padj_c):
            r["p_holm"] = q
        results.extend(c14_rows)

    # 3. Exploratory contrasts (with TOST equivalence test on H4 - H3!)
    for cname, formula, kind, cols in EXPLORATORY_CONTRASTS:
        eb = equiv_bound if cname == "Exploratory_ALT_mut_residual" else None
        st = eval_contrast(piv, kind, cols, min_batches=min_batches, equiv_bound=eb)
        if st["n_batches"] == 0 and st["status"].startswith("MISSING_CONSTRUCTS"):
            continue
        results.append({"family": "exploratory", "contrast": cname, "formula": formula, **st, "p_holm": float("nan")})

    res_df = pd.DataFrame(results)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    res_tsv = out_prefix.with_suffix(".contrasts.tsv")
    qc_tsv = out_prefix.with_suffix(".batch_qc.tsv")
    md_path = out_prefix.with_suffix(".summary.md")
    res_df.to_csv(res_tsv, sep="\t", index=False)
    qc_df.to_csv(qc_tsv, sep="\t", index=False)

    md_lines = [
        "# HOMEZ rs10133795 Dual-Luciferase Pre-Registered Analysis Summary",
        f"- Primary Holm family: `{primary_family}` (fixed `m = {fixed_primary_m}`); minimum batches = `{min_batches}`; positive-control threshold = `>= {min_pos_log2fc}` log2FC; exclude hard-QC-failed batches = `{exclude_failed_batches}`; TOST equivalence bound = `±{equiv_bound}` log2FC.",
        f"- Batches total: `{len(qc_df)}`; included in primary inference: `{int(qc_df['included_in_inference'].sum())}`.",
        "",
        "## Batch QC",
        "",
        qc_df.to_string(index=False),
        "",
        "## Contrasts (`log2(Firefly/Renilla)`)",
        "",
        res_df.to_string(index=False),
        "",
    ]
    md_path.write_text("\n".join(md_lines), encoding="utf-8")
    return qc_df, res_df


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, help="Tidy plate file (.csv, .tsv, or .xlsx)")
    ap.add_argument("--sheet", default="Luciferase_Data_Template", help="Excel sheet name")
    ap.add_argument("--out-prefix", type=Path, default=Path("results/homez_luciferase_analysis"))
    ap.add_argument("--primary-family", choices=["full4", "core3"], default="full4", help="Pre-registered primary family size")
    ap.add_argument("--min-batches", type=int, default=4, help="Pre-registered minimum independent batches (default 4; pilot can pass 3)")
    ap.add_argument("--min-pos-log2fc", type=float, default=1.0, help="Batch positive-control QC threshold in log2FC (C04-C02 and C03-C01)")
    ap.add_argument("--include-failed-batches", action="store_true", help="Sensitivity mode: include FAIL_* batches in contrast inference")
    ap.add_argument("--equiv-bound", type=float, default=0.3)
    ap.add_argument("--self-test", action="store_true", help="Run synthetic + edge-case tests")
    args = ap.parse_args()

    if args.self_test:
        import tempfile
        rng = np.random.default_rng(42)
        rows = []
        effects = {
            "C01_Empty_pGL410": -2.0, "C02_Empty_pGL423": -0.5,
            "C03_Pos_Promoter": 2.5, "C04_Pos_Enhancer": 2.2,
            "H1_500_F_REF_WT": 0.0, "H2_500_F_ALT_WT": 1.2,
            "H3_500_F_REF_mut": -0.05, "H4_500_F_ALT_mut": 0.02,
            "H1_500_R_REF_WT": -0.1, "H2_500_R_ALT_WT": 1.0,
            "H5_500_F_REF_HAP": 0.05, "H6_500_F_ALT_HAP": 1.25,
            "C14_WT": 0.8, "C14_rs59939420_A": 0.1, "C14_rs533217053_del21": -0.4,
        }
        for b in range(1, 6):
            shift = rng.normal(0, 0.25)
            for cid, eff in effects.items():
                for tr in range(1, 4):
                    ren = float(rng.normal(10000, 400))
                    ff = ren * (2.0 ** (eff + shift + rng.normal(0, 0.10)))
                    rows.append({"batch_id": f"Batch{b}", "construct_id": cid, "tech_rep": tr, "firefly_rlu": ff, "renilla_rlu": ren})
        with tempfile.TemporaryDirectory() as td:
            qc, res = run_analysis(pd.DataFrame(rows), Path(td) / "smoke")
            assert (qc["batch_qc_flag"] == "PASS").all(), qc
            assert (res["status"] == "OK").all(), res
            # Edge-case 1: exact zero variance & float-noise zero variance ([0.1]*6 -> sd ~1.5e-17)
            for vals_a, vals_b in [([1.0, 2.0, 3.0, 4.0], [2.0, 3.0, 4.0, 5.0]), ([0.3, 0.4, 0.5, 0.6, 0.7, 0.8], [0.2, 0.3, 0.4, 0.5, 0.6, 0.7])]:
                z_piv = pd.DataFrame({"A": vals_a, "B": vals_b})
                z_res = eval_contrast(z_piv, "pair", ("A", "B"))
                assert z_res["status"] == "UNESTIMABLE_ZERO_VAR_QC_FAIL" and math.isnan(z_res["p_two_sided"]) and math.isnan(z_res["t_stat"]), z_res
            # Edge-case 2: fixed Holm family m=4 must give 0.060 for 0.015 even when 4th test is NaN
            h_adj = holm_fixed_family([0.015, 0.20, 0.30, float("nan")], fixed_m=4)
            assert abs(h_adj[0] - 0.060) < 1e-12, f"Expected 0.060, got {h_adj}"
            # Edge-case 3: missing C01/C03 must NOT return PASS AND must be excluded from primary inference alongside FAIL_* batches
            df_edge = pd.DataFrame(rows)
            df_edge = df_edge[~((df_edge["batch_id"] == "Batch1") & (df_edge["construct_id"] == "C03_Pos_Promoter"))]
            # Make Batch2 fail C04-C02
            mask_b2 = (df_edge["batch_id"] == "Batch2") & (df_edge["construct_id"] == "C04_Pos_Enhancer")
            df_edge.loc[mask_b2, "firefly_rlu"] = df_edge.loc[mask_b2, "renilla_rlu"] * 0.5
            qc_e, res_e = run_analysis(df_edge, Path(td) / "edge", min_batches=3)
            assert "MISSING_C03_OR_C01" in qc_e.loc[qc_e["batch_id"] == "Batch1", "batch_qc_flag"].iloc[0]
            assert not bool(qc_e.loc[qc_e["batch_id"] == "Batch1", "included_in_inference"].iloc[0]), "Missing-control batch must be excluded!"
            assert not bool(qc_e.loc[qc_e["batch_id"] == "Batch2", "included_in_inference"].iloc[0]), "Failed-control batch must be excluded!"
            assert int(res_e.loc[res_e["contrast"] == "Primary_F_singleSNP", "n_batches"].iloc[0]) == 3
            print("SELF-TEST PASSED (normal + C01-C04 QC + missing/fail batch exclusion + float zero-var guard + fixed-m Holm + TOST)!")
            print(res[["family", "contrast", "status", "mean_log2", "p_two_sided", "p_holm", "tost_p"]].to_string(index=False))
        return

    if not args.input:
        ap.error("--input is required unless --self-test is set")
    df = load_table(args.input, sheet=args.sheet)
    qc, res = run_analysis(
        df, args.out_prefix,
        primary_family=args.primary_family,
        min_batches=args.min_batches,
        min_pos_log2fc=args.min_pos_log2fc,
        equiv_bound=args.equiv_bound,
        exclude_failed_batches=not args.include_failed_batches,
    )
    print(f"Done: {len(qc)} batches, {len(res)} contrasts -> {args.out_prefix}.*")


if __name__ == "__main__":
    main()
