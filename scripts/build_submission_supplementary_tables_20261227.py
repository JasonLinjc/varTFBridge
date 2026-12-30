#!/usr/bin/env python3
"""Assemble versioned submission supplementary tables (2026-12-27) without modifying frozen originals."""

from __future__ import annotations

import argparse
import csv
import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
MDIR = REPO / "manuscript" / "foodie_integrative_analysis_20261123"
FROZEN_DIR = MDIR / "supplementary_tables"
SUB_DIR: Path

AUDIT_EXT = REPO / "reports" / "k562_two_external_ld_20261224" / "results" / "audited_S2_external.tsv"
POLYFUN_MODELS = REPO / "reports" / "k562_polyfun_ld_20261224" / "results" / "models.tsv"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_polyfun_summary() -> dict[tuple[str, str], dict[str, str]]:
    """Aggregate PolyFun 337K UKB LD sensitivity runs per (rsid, trait)."""
    by_key: dict[tuple[str, str], list[dict[str, str]]] = {}
    with POLYFUN_MODELS.open("rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            key = (row["anchor"], row["trait"])
            by_key.setdefault(key, []).append(row)

    out: dict[tuple[str, str], dict[str, str]] = {}
    for key, rows in by_key.items():
        n_total = len(rows)
        done_rows = [r for r in rows if r["state"] == "completed"]
        pf_fm_reg = [r for r in rows if r["method"] == "fm" and r["ref"] == "pf" and r["scope"] == "region" and r["state"] == "completed"]
        uk_fm_reg = [r for r in rows if r["method"] == "fm" and r["ref"] == "uk" and r["scope"] == "region" and r["state"] == "completed"]
        pf_su_loc = [r for r in rows if r["method"] == "su" and r["ref"] == "pf" and r["scope"] == "local" and r["state"] == "completed"]
        pf_su_reg = [r for r in rows if r["method"] == "su" and r["ref"] == "pf" and r["scope"] == "region" and r["state"] == "completed"]
        timed_out = [r for r in rows if r["state"] != "completed"]

        def fmt_range(sub: list[dict[str, str]]) -> str:
            vals = [float(r["pip"]) for r in sub if r.get("pip", "NA") not in ("NA", "")]
            if not vals:
                return "NA"
            if len(vals) == 1:
                return f"{vals[0]:.6g}"
            return f"{min(vals):.6g}..{max(vals):.6g}"

        if key[0] == "rs533217053":
            note = (
                "Same-source UKB 337K PolyFun LD sensitivity on in-block matched subset (15,083 SNPs; 3,251 variants outside "
                "hg19 chr14:73-76Mb block; not strict PSD min_eig=-0.111). 14/16 models completed; 2 PolyFun SuSiE (region & "
                "concordant subset) timed out at 10h. All 14 completed models rank rs533217053 #1 in singleton CS "
                "(FINEMAP PIP>=0.998, minimum 0.998366), but full/subset FINEMAP hits causal-count cap on both panels and "
                "rs544453779 (r=0.968 PolyFun, 0.986 UKB25K) is not independently excluded. Retain exploratory Tier 2A."
            )
        else:
            note = (
                "Same-source UKB 337K PolyFun LD sensitivity (hg19 chr19:0-3Mb block; min_eig=-0.019). 16/16 models completed. "
                "rs112624009 stays in 4-5 member CS across all 16 models, but lead switches with rs8103761 by LD panel and window "
                "(FINEMAP region 0.53-0.64 UKB25K -> 0.37-0.38 PolyFun vs rs8103761 0.43-0.48; SuSiE region 0.457 -> 0.355 vs 0.375). "
                "Support is CS-level only; retain exploratory Tier 2A."
            )

        out[key] = {
            "polyfun_evaluated": "True",
            "polyfun_models_completed": f"{len(done_rows)}/{n_total}",
            "polyfun_models_timed_out": str(len(timed_out)),
            "polyfun_fm_region_ukb25k_pip": fmt_range(uk_fm_reg),
            "polyfun_fm_region_pf337k_pip": fmt_range(pf_fm_reg),
            "polyfun_su_local_pf337k_pip": fmt_range(pf_su_loc),
            "polyfun_su_region_pf337k_pip": fmt_range(pf_su_reg),
            "polyfun_summary_note": note,
        }
    return out


TIER_SENSITIVITY_NOTES: dict[tuple[str, str], str] = {
    ("rs8076066", "MCH"): (
        "Original K=10 adaptive member drops at new fixed vare=0.01 (0.4229->0.0117; SuSiE nonmember); "
        "mechanical re-application of exploratory rule would drop from Tier 2B (2/3->1/3). Frozen tier retained; flagged."
    ),
    ("rs2281479", "MSCV"): (
        "Lost FINEMAP CS membership in both full-region reruns (MAC>=20: 0/4; MAC>=50: 2/2; SuSiE PIP=0.000446 nonmember); "
        "mechanical re-application would drop from Tier 2B (1/3). Frozen tier retained; flagged as weak/filter-dependent."
    ),
    ("rs731499", "RBC"): (
        "Full-region same-cap repeat drifted (0.2924->2.49e-8, cap-saturated); MAC-filtered 6/6 in 17-18 member CS; "
        "recovered SuSiE PIP=0.7741 failed purity filter (no qualifying CS), yielding 2/3 rather than 2/2. Frozen Tier 2A retained; flagged."
    ),
    ("rs28605390", "IRF"): (
        "Original Kmax=15 search numerically invalid (36,289 negative-h2, 49,980 nonfinite-SD configs associated with a "
        "collinear rare-variant triple; unique cause not established) and excluded from robustness; MAC-filtered 3/6 in "
        "4-member CS (PIP~0.025); K=10/vare=0 loses CS without mismatch. Frozen Tier 2B retained; flagged."
    ),
    ("rs533217053", "MCH"): (
        "21-bp deletion PIP>=0.998 (minimum 0.998366) across UKB 25K and 337K PolyFun in-block matched FINEMAP (singleton CS) "
        "and 1KGP, but full-region FINEMAP hits cap and near-proxy rs544453779 (r=0.986 UKB25K, 0.968 PolyFun, 1.0 in 489 1KGP EUR) "
        "is not independently excluded. Frozen Tier 2A retained."
    ),
    ("rs112624009", "RBCDW"): (
        "Recovered SuSiE PIP=0.4553 (5-member CS). Stays in 4-5 member CS across both UKB LD panels (25K and 337K PolyFun, 16/16), "
        "but lead switches with rs8103761 across LD panels/windows; 1KGP full-region fails with z-LD mismatch (-8.79). CS-level only; frozen Tier 2A retained."
    ),
    ("rs2281825", "HLSRP"): (
        "Proxy rs12588499 r2=0.9938 pairwise residual 5.02 (full-region conditional residual<=1.56); SuSiE missing; "
        "K=10/vare=0 control recovers CS membership without nonzero mismatch. Retained without exclusion."
    ),
    ("rs12121609", "RBC"): (
        "Stable in 7-member CS across FINEMAP runs; boundary/drift warning involves distal boundary signal rs59963955 (SuSiE PIP=0.705), not target."
    ),
    ("rs11122174", "HC"): "K=10/vare=0 control recovers CS membership without nonzero mismatch.",
    ("rs113684685", "IRF"): "K=10/vare=0 control recovers CS membership without nonzero mismatch.",
    ("rs2072596", "MSCV"): "K=10/vare=0 control recovers CS membership without nonzero mismatch; coding KLF1 p.F182L.",
    ("rs12654812", "HP"): "K=10/vare=0 control recovers CS membership without nonzero mismatch.",
}


DROP_NON_ENGLISH_AUDIT_COLS = {"audit_review_zh", "audit_interpretation_zh"}


def build_s2b() -> Path:
    pf_map = build_polyfun_summary()
    pf_cols = [
        "polyfun_evaluated",
        "polyfun_models_completed",
        "polyfun_models_timed_out",
        "polyfun_fm_region_ukb25k_pip",
        "polyfun_fm_region_pf337k_pip",
        "polyfun_su_local_pf337k_pip",
        "polyfun_su_region_pf337k_pip",
        "polyfun_summary_note",
        "audit_posthoc_tier_sensitivity_note",
    ]
    out_path = SUB_DIR / "Supplementary_Table_S2b_K562_44_finemapping_and_LD_audit_20261227.tsv"
    with AUDIT_EXT.open("rt", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        in_cols = [c for c in (reader.fieldnames or []) if c not in DROP_NON_ENGLISH_AUDIT_COLS]
        rows = list(reader)

    if len(rows) != 44:
        raise ValueError(f"Expected 44 rows in {AUDIT_EXT}, got {len(rows)}")

    seen_keys = {(row["rsid"], row["trait"]) for row in rows}
    missing_notes = sorted(set(TIER_SENSITIVITY_NOTES) - seen_keys)
    if missing_notes:
        raise ValueError(f"TIER_SENSITIVITY_NOTES keys not found in S2b: {missing_notes}")

    out_cols = in_cols + pf_cols
    with out_path.open("wt", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=out_cols, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            key = (row["rsid"], row["trait"])
            pf = pf_map.get(
                key,
                {
                    "polyfun_evaluated": "False",
                    "polyfun_models_completed": "NA",
                    "polyfun_models_timed_out": "NA",
                    "polyfun_fm_region_ukb25k_pip": "NA",
                    "polyfun_fm_region_pf337k_pip": "NA",
                    "polyfun_su_local_pf337k_pip": "NA",
                    "polyfun_su_region_pf337k_pip": "NA",
                    "polyfun_summary_note": "NA",
                },
            )
            row_out = {c: row[c] for c in in_cols}
            row_out.update(pf)
            row_out["audit_posthoc_tier_sensitivity_note"] = TIER_SENSITIVITY_NOTES.get(
                key, "No tier-rule membership change observed in posthoc 2026-12-24 audit."
            )
            writer.writerow(row_out)
    print(f"Wrote {out_path} ({len(rows)} rows x {len(out_cols)} cols)")
    return out_path


def main() -> None:
    global SUB_DIR
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--public-s1", type=Path, required=True)
    parser.add_argument("--source-prefix", help="Private root for S1 validation")
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    SUB_DIR = args.out_dir.resolve()
    verifier = REPO / "skills/project-evidence-manager/scripts/verify_public_s1.py"
    command = [
        sys.executable, str(verifier),
        "--source", str(FROZEN_DIR / "Supplementary_Table_S1_K562_210_candidates.tsv"),
        "--public", str(args.public_s1),
    ]
    if args.source_prefix:
        command.extend(["--source-prefix", args.source_prefix])
    subprocess.run(command, check=True)
    SUB_DIR.mkdir(parents=True, exist_ok=False)
    shutil.copy2(args.public_s1, SUB_DIR / "Supplementary_Table_S1_K562_210_candidates_v2_public.tsv")
    s2_name = "Supplementary_Table_S2_K562_44_prioritized.tsv"
    shutil.copy2(FROZEN_DIR / s2_name, SUB_DIR / s2_name)

    # 2. Build S2b additive audit overlay (44 -> 5 -> 2 external 1KGP + 337K PolyFun)
    build_s2b()

    # 3. Build corrected versioned S3 and S4
    subprocess.run(
        [
            sys.executable,
            str(REPO / "scripts" / "build_case_directional_table.py"),
            "--out-tsv",
            str(SUB_DIR / "Supplementary_Table_S3_case_directional_alignment_v2.tsv"),
        ],
        check=True,
    )
    subprocess.run(
        [
            sys.executable,
            str(REPO / "scripts" / "build_supplementary_s4_table.py"),
            "--out-tsv",
            str(SUB_DIR / "Supplementary_Table_S4_AG2_unassigned_8variants_v2.tsv"),
        ],
        check=True,
    )

    # 4. Validate S2b preserves all 102 frozen S2 columns intact using verify_overlay.py
    verify_script = REPO / "skills" / "project-evidence-manager" / "scripts" / "verify_overlay.py"
    res = subprocess.run(
        [
            sys.executable,
            str(verify_script),
            "--source",
            str(FROZEN_DIR / "Supplementary_Table_S2_K562_44_prioritized.tsv"),
            "--overlay",
            str(SUB_DIR / "Supplementary_Table_S2b_K562_44_finemapping_and_LD_audit_20261227.tsv"),
            "--key",
            "variant_key",
            "--key",
            "trait",
            "--key",
            "locus_id",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    (SUB_DIR / "s2b_overlay_validation.json").write_text(res.stdout, encoding="utf-8")
    print("verify_overlay.py PASSED:", res.stdout.strip())

    # 5. Refresh SHA256SUMS.txt across all submission tables and documentation in SUB_DIR
    manifest_files = sorted(
        p for p in SUB_DIR.iterdir() if p.is_file() and p.name != "SHA256SUMS.txt"
    )
    lines = [f"{sha256(p)}  {p.name}" for p in manifest_files]
    (SUB_DIR / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Refreshed {SUB_DIR / 'SHA256SUMS.txt'} ({len(lines)} files)")


if __name__ == "__main__":
    main()
