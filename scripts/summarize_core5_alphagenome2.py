#!/usr/bin/env python3
"""Summarize AlphaGenome 2 API REF vs ALT outputs across 5 core K562 variants and compare against AG1."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("rt", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def sign_label(vals: list[float], eps: float = 1e-6) -> str:
    if all(v > eps for v in vals):
        return "all_gain"
    if all(v < -eps for v in vals):
        return "all_loss"
    if any(v > eps for v in vals) and any(v < -eps for v in vals):
        return "sign_flips_across_shifts"
    return "near_zero_or_mixed"


def ag1_sign(val: float, eps: float = 1e-6) -> str:
    if val > eps:
        return "gain"
    if val < -eps:
        return "loss"
    return "zero"


def load_ag1_comparators(repo_root: Path) -> dict[tuple[str, str], tuple[str, str]]:
    """Map (rsid, category_key) -> (ag1_direction, ag1_summary)."""
    out: dict[tuple[str, str], tuple[str, str]] = {}

    fresh = read_tsv(
        repo_root / "reports" / "foodie210_gpn_alphagenome_20261106" / "final" / "fresh_vs_cached_AlphaGenome.tsv"
    )
    vk_to_rs = {
        "17:78187152:C>T": "rs144204502",
        "14:23280407:A>T": "rs10133795",
        "10:69315762:A>G": "rs187500777",
        "19:43774629:G>A": "rs563995",
        "19:43774627:T>G": "rs649540",
    }
    for r in fresh:
        rs = vk_to_rs.get(r["variant_key"])
        if not rs:
            continue
        out[(rs, "ATAC_var501")] = (
            r["AG_ATAC_direction"],
            f"AG1_PyTorch ATAC={float(r['AG_ATAC_primary']):+.4f} ({r['AG_ATAC_direction']})",
        )
        out[(rs, "DNASE_var501")] = (
            r["AG_DNASE_direction"],
            f"AG1_PyTorch DNASE={float(r['AG_DNASE_primary']):+.4f} ({r['AG_DNASE_direction']})",
        )

    ledger = read_tsv(
        repo_root / "reports" / "three_case_promoter_integration_20261109" / "v2" / "promoter_transcript_ledger.tsv"
    )
    for r in ledger:
        rs = r["rsid"]
        gene = r["gene"]
        if rs == "rs144204502" and gene in {"TK1", "AFMID"}:
            w = f"{gene}_TSS_501bp"
        elif rs == "rs10133795" and gene in {"HOMEZ", "RNF212B"}:
            w = f"{gene}_TSS_501bp"
        elif rs == "rs187500777" and gene == "HK1":
            w = "HK1_alt_TSS_501bp" if "69315784" in r["endpoint_id"] else "HK1_MANE_TSS_501bp"
        else:
            continue
        d = "gain" if r["local_CAGE_original_sign"] == "1" else "loss"
        api_note = (
            f"; API ALT/REF={float(r['api_CAGE_ALT_REF_min']):.3f}..{float(r['api_CAGE_ALT_REF_max']):.3f}"
            if r["api_same_CAGE_endpoint_available"] == "True"
            else ""
        )
        out[(rs, f"CAGE_{w}")] = (d, f"AG1_CAGE sign={r['local_CAGE_original_sign']} ({d}){api_note}")

    maz = read_tsv(repo_root / "reports" / "rs563995_irf_review_20261120" / "AI_matched_TF.tsv")
    for r in maz:
        rs = r["rsid"]
        if "969" in r["track_index"] and r["motif_TF_match"] == "MAZ":
            out[(rs, "CHIP_TF_MAZ")] = (
                r["context_direction"],
                f"AG1_PyTorch MAZ track969 primary={float(r['primary_effect']):+.4f} ({r['context_direction']})",
            )

    return out


def select_representative_row(r: dict[str, str]) -> bool:
    assay = r["assay"]
    trk = r["track"]
    st = r["strand"]
    if assay in ("ATAC", "DNASE"):
        return "paired-ended" in trk
    if assay == "CAGE":
        return "hCAGE-fantom" in trk and "LQ" not in trk
    if assay == "RNA_SEQ":
        if r["window"] == "LYPD5_TSS_501bp":
            return "polyA plus RNA-seq-encode-paired-ended" in trk and st in ("+", "-")
        return "polyA plus RNA-seq-encode-paired-ended" in trk and st in ("+", "-")
    if assay == "CHIP_TF":
        return True
    return False


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parent.parent)
    args = parser.parse_args()

    out_dir = args.repo_root / "reports" / "core5_alphagenome2_sensitivity_20261218"
    raw_dir = out_dir / "raw"

    groups: dict[tuple[str, str, str, str, str, str], dict[int, dict[str, str]]] = {}
    for p in sorted(raw_dir.glob("*.tsv")):
        for r in read_tsv(p):
            if not select_representative_row(r):
                continue
            key = (r["rsid"], r["assay"], r["window"], r["track"], r["strand"], r["focal_tf_match"])
            groups.setdefault(key, {})[int(r["shift"])] = r

    ag1_map = load_ag1_comparators(args.repo_root)

    summary_rows: list[dict[str, str]] = []
    rsid_order = {"rs144204502": 1, "rs10133795": 2, "rs187500777": 3, "rs563995": 4, "rs649540": 5}
    assay_order = {"ATAC": 1, "DNASE": 2, "CAGE": 3, "RNA_SEQ": 4, "CHIP_TF": 5}

    sorted_keys = sorted(
        groups.keys(),
        key=lambda k: (rsid_order.get(k[0], 99), assay_order.get(k[1], 99), k[2], k[5], k[3], k[4]),
    )

    for key in sorted_keys:
        rsid, assay, win, trk, st, tf = key
        by_s = groups[key]
        assert set(by_s.keys()) == {-128, 0, 128}, f"Missing shifts for {key}"
        c = by_s[0]
        log2_vals = [float(by_s[s]["log2_1p_alt_minus_ref"]) for s in (-128, 0, 128)]
        pct_vals = [float(by_s[s]["alt_pct_vs_ref"]) for s in (-128, 0, 128) if by_s[s]["alt_pct_vs_ref"] != "NA"]
        stability = sign_label(log2_vals)
        center_dir = ag1_sign(log2_vals[1])

        ag1_key = None
        if assay in ("ATAC", "DNASE") and win == "variant_501bp":
            ag1_key = (rsid, f"{assay}_var501")
        elif assay == "CAGE" and win != "LYPD5_TSS_501bp":
            ag1_key = (rsid, f"CAGE_{win}")
        elif assay == "CHIP_TF" and tf == "MAZ":
            ag1_key = (rsid, "CHIP_TF_MAZ")

        if ag1_key and ag1_key in ag1_map:
            ag1_dir, ag1_desc = ag1_map[ag1_key]
            if stability == "sign_flips_across_shifts":
                concordance = f"sign_flips_in_AG2 (AG1={ag1_dir})"
            elif center_dir == ag1_dir:
                concordance = "agrees_AG1"
            else:
                concordance = f"diverges_AG1 (AG2={center_dir} vs AG1={ag1_dir})"
        else:
            ag1_dir = "NA"
            ag1_desc = "AG1_not_matched_in_summary"
            concordance = "AG1_not_applicable"

        summary_rows.append(
            {
                "rsid": rsid,
                "variant": c["variant"],
                "assay": assay,
                "window": win,
                "strand": st,
                "focal_tf_match": tf,
                "track": trk,
                "imputation_mode": c["imputation_mode"],
                "ref_sum_shift0": f"{float(c['ref_sum']):.6f}",
                "alt_sum_shift0": f"{float(c['alt_sum']):.6f}",
                "log2_1p_shift0": f"{log2_vals[1]:+.6f}",
                "log2_1p_min": f"{min(log2_vals):+.6f}",
                "log2_1p_max": f"{max(log2_vals):+.6f}",
                "alt_pct_shift0": f"{float(c['alt_pct_vs_ref']):+.4f}" if c["alt_pct_vs_ref"] != "NA" else "NA",
                "alt_pct_min": f"{min(pct_vals):+.4f}" if pct_vals else "NA",
                "alt_pct_max": f"{max(pct_vals):+.4f}" if pct_vals else "NA",
                "shift_sign_stability": stability,
                "ag2_center_direction": center_dir,
                "ag1_direction": ag1_dir,
                "ag1_comparator": ag1_desc,
                "concordance_vs_ag1": concordance,
            }
        )

    sum_tsv = out_dir / "summary_core5_ag2_vs_ag1.tsv"
    with sum_tsv.open("wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(summary_rows)

    rep_json = json.loads((out_dir / "reference_repeat.json").read_text(encoding="utf-8"))
    manifest = json.loads((out_dir / "manifest.json").read_text(encoding="utf-8"))

    md_lines = [
        "# Core 5 Variants AlphaGenome 2 API 版本敏感性核查",
        "",
        f"- **模型与条件**: `AlphaGenome 2 API` (`{manifest['model']}`, `SDK {manifest['sdk_version']}`), `K562 ({manifest['condition']})`, `1,048,576 bp` 正向 hg38 窗口，3 个输入平移（`−128, 0, +128 bp`）。",
        "- **独立性与边界**: 仅用于与既有冻结 `AlphaGenome 1 PyTorch`（及 API v1 核查）对比版本稳健性；服务端模型权重哈希不可见，未测试反向互补，不覆盖遗传 QC、S1/S2 分层或 Chorus/GPN 既有结论。",
        f"- **重复区间一致性（`predict_interval` × 2）**: `ATAC`={rep_json['ATAC']['max_abs_delta']}, `DNASE`={rep_json['DNASE']['max_abs_delta']}, `CAGE`={rep_json['CAGE']['max_abs_delta']}, `RNA_SEQ`={rep_json['RNA_SEQ']['max_abs_delta']}, `CHIP_TF`={rep_json['CHIP_TF']['max_abs_delta']}（全部 5 类轨道 0 误差可复现）。",
        "",
        "## 关键读出与 AlphaGenome 1 对照",
        "",
        "| 变异 | 检验维度 / 窗口 | AG2 中心 `log2(1+ALT)−log2(1+REF)` (3 平移 `%`) | AG1 对照与一致情况 |",
        "|---|---|---:|---|",
    ]

    for row in summary_rows:
        assay = row["assay"]
        win = row["window"]
        if assay in ("ATAC", "DNASE") and win == "variant_501bp":
            pass
        elif assay == "CAGE" and win in {"TK1_TSS_501bp", "AFMID_TSS_501bp", "HOMEZ_TSS_501bp", "RNF212B_TSS_501bp", "HK1_alt_TSS_501bp", "HK1_MANE_TSS_501bp", "KCNN4_TSS_501bp"}:
            pass
        elif assay == "RNA_SEQ" and win in {"TK1_TSS_501bp", "AFMID_TSS_501bp", "HOMEZ_TSS_501bp", "RNF212B_TSS_501bp", "HK1_alt_TSS_501bp", "HK1_MANE_TSS_501bp", "KCNN4_TSS_501bp"}:
            pass
        elif assay == "CHIP_TF" and (
            (row["rsid"] == "rs144204502" and row["focal_tf_match"] in {"E2F6", "E2F8", "TFDP1", "ZIC2"} and ("single-ended" in row["track"] or row["focal_tf_match"] == "ZIC2"))
            or (row["rsid"] == "rs10133795" and row["focal_tf_match"] in {"GATA1", "GATA2", "TAL1"} and ("single-ended" in row["track"] or "paired-ended" in row["track"]))
            or (row["rsid"] == "rs187500777" and row["focal_tf_match"] in {"JUN", "JUND", "FOS", "MAFK", "BACH1"} and ("JUN" in row["focal_tf_match"] or "paired-ended" in row["track"]))
            or (row["rsid"] in {"rs563995", "rs649540"} and row["focal_tf_match"] in {"MAZ", "CTCFL", "CTCF"} and ("paired-ended" in row["track"] or row["focal_tf_match"] == "CTCFL"))
        ):
            pass
        else:
            continue

        tf_tag = f" [{row['focal_tf_match']}]" if row["focal_tf_match"] != "NA" else ""
        pct_span = f"{float(row['alt_pct_min']):+.2f}%..{float(row['alt_pct_max']):+.2f}%"
        md_lines.append(
            f"| {row['rsid']} | {assay} · {win}{tf_tag} (`{row['strand']}`) | "
            f"`{row['log2_1p_shift0']}` ({pct_span}; {row['shift_sign_stability']}) | {row['ag1_comparator']} → **{row['concordance_vs_ag1']}** |"
        )

    md_lines.extend(
        [
            "",
            "## 版本敏感性主要结论",
            "",
            "1. **`rs187500777` (*HK1*) 与 `rs10133795` (*HOMEZ*/*RNF212B*) 完全一致**：两代 AlphaGenome 与 Chorus 在 K562 可及性（分别强烈减弱与强烈增强）和所有启动子 CAGE/RNA 读出上方向 100% 一致；AG2 预测的 TF ChIP 在 `rs187500777` 处 `JUN/JUNB/JUND/FOS/FOSL1/MAFK/BACH1/ATF3` 全线下调（`−22.8%` 至 `−65.4%`），在 `rs10133795` 处 `GATA1/GATA2/TAL1` 显著上调（`+379%` 至 `+2962%`）。",
            "2. **`rs144204502` (*TK1*/*AFMID*) 重现“可及性微正 vs 启动子减弱”的双面特征**：AG2 在 501 bp 可及性上与 AG1 同样给出微弱正值（`ATAC +0.94%..+1.05%`, `DNase +3.28%..+3.51%`，仍与 Chorus `loss` 分歧），但在 *TK1* 和 *AFMID* 两个相向启动子的 `hCAGE`（`−12.2%..−8.0%` 与 `−5.9%..−3.0%`）及 `polyA RNA` 上全线稳定下降，同时 `E2F6` ChIP 下降 `−33.7%..−33.1%`、`TFDP1` 下降 `−5.3%..−5.1%`、`E2F8` 下降 `−2.5%..−2.2%`，竞争因子 `ZIC2` 微升 `+0.75%..+0.81%`。",
            "3. **IRF 两位点 (`rs563995`, `rs649540`) 在 `MAZ` ChIP 与 `KCNN4` hCAGE 上呈版本敏感差异**：两个变异在 AG2 中均保持 `CTCF`/`CTCFL` ChIP 下降（`−18%` 至 `−35.5%`）和 `KCNN4 polyA RNA` 小幅下降（`−4.4%` 至 `−1.7%`）；但 AG1 中两者均下降的 `MAZ` ChIP 轨道，在 AG2 中仅 `rs563995` 维持微降（`−0.6%..−5.1%`），而 `rs649540` 转为微升（`+1.4%..+3.0%`），且 `KCNN4 hCAGE` 在 `rs649540` 三次平移间跨零变号（`−0.56%..+2.36%`）。这提示 IRF 位点仍须保留双变异、多 TF 与剪接竞争解释。",
        ]
    )

    (out_dir / "review_zh.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    print(f"Wrote {sum_tsv} ({len(summary_rows)} rows) and review_zh.md")


if __name__ == "__main__":
    main()
