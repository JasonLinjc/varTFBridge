#!/usr/bin/env python3
"""Build equal-coverage and replicate-intersection K562 cFOOT-seq controls.

Inputs (read-only):
  - cfoot_prjna1140376/results/K562/bindetect/*/*_overview.txt
  - cfoot_prjna1140376/results/K562/merged_footprints/SRR30002062.FootTrack_bound_union.bed
  - cfoot_prjna1140376/results/K562/merged_footprints/SRR30002063.FootTrack_bound_union.bed

Outputs (written into --out-dir):
  - cFOOT_rep_intersect.raw.bed3 & .FP10.bed3
  - cFOOT_matched_FOODIE.raw.bed3  (top mean-score dual-bound intervals matched to K562 FOODIE FPraw bp)
  - cFOOT_matched_FOODIE.FP10.bed3 (top mean-score dual-bound intervals, padded +-10 bp and merged, matched to K562 FOODIE FP10 bp)
  - matched_cfoot_manifest.json
"""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from pathlib import Path

TARGET_FPRAW_BP = 1_290_704  # K562 FOODIE260818 FPraw merged bp (all chroms)
TARGET_FP10_BP = 2_303_501   # K562 FOODIE260818 FP10 merged bp (autosomes, 46,270 merged intervals)
AUTO = {f"chr{i}" for i in range(1, 23)}


def merge_intervals(iv_dict: dict[str, list[tuple[int, int]]]) -> tuple[dict[str, list[tuple[int, int]]], int, int]:
    merged: dict[str, list[tuple[int, int]]] = {}
    n_iv = 0
    tot_bp = 0
    for ch in sorted(iv_dict.keys()):
        segs = sorted(iv_dict[ch])
        out: list[tuple[int, int]] = []
        cs, ce = segs[0]
        for s, e in segs[1:]:
            if s <= ce:
                if e > ce:
                    ce = e
            else:
                out.append((cs, ce))
                tot_bp += ce - cs
                cs, ce = s, e
        out.append((cs, ce))
        tot_bp += ce - cs
        n_iv += len(out)
        merged[ch] = out
    return merged, n_iv, tot_bp


def write_bed(path: Path, merged: dict[str, list[tuple[int, int]]]) -> None:
    with path.open("w", encoding="utf-8") as f:
        for ch in sorted(merged.keys()):
            for s, e in merged[ch]:
                f.write(f"{ch}\t{s}\t{e}\n")


def pad_and_merge(merged: dict[str, list[tuple[int, int]]], pad: int) -> tuple[dict[str, list[tuple[int, int]]], int, int]:
    padded: dict[str, list[tuple[int, int]]] = {}
    for ch, segs in merged.items():
        padded[ch] = [(max(0, s - pad), e + pad) for s, e in segs]
    return merge_intervals(padded)


def binary_search_threshold(items: list[tuple[float, str, int, int]], target_bp: int, pad: int) -> tuple[float, dict[str, list[tuple[int, int]]], int, int]:
    """Find highest score cutoff whose merged (padded) autosomal+all interval bp >= target_bp."""
    # items sorted descending by score
    lo, hi = 1, len(items)
    best = None
    while lo <= hi:
        mid = (lo + hi) // 2
        iv: dict[str, list[tuple[int, int]]] = defaultdict(list)
        for _, ch, s, e in items[:mid]:
            iv[ch].append((max(0, s - pad), e + pad))
        merged, n_iv, bp = merge_intervals(iv)
        if bp >= target_bp:
            best = (items[mid - 1][0], mid, merged, n_iv, bp)
            hi = mid - 1
        else:
            lo = mid + 1
    assert best is not None, "Could not reach target bp even with all dual-bound intervals"
    thr, n_raw, merged, n_iv, bp = best
    print(f"pad={pad}: cutoff_score={thr:.5f} raw_entries={n_raw:,} merged_iv={n_iv:,} merged_bp={bp:,} (target={target_bp:,})", flush=True)
    return thr, merged, n_iv, bp


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cfoot-k562", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)

    # Scan all BINDetect overview tables; keep unique (chr, start, end) with max mean score among dual-bound (bound1==1 & bound2==1)
    best_by_coord: dict[tuple[str, int, int], float] = {}
    n_files = 0
    n_dual_rows = 0
    for ov in sorted((args.cfoot_k562 / "bindetect").glob("*/*_overview.txt")):
        n_files += 1
        with ov.open("r", encoding="utf-8") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            i_chr = hdr.index("TFBS_chr")
            i_s = hdr.index("TFBS_start")
            i_e = hdr.index("TFBS_end")
            i_s1 = hdr.index("SRR30002062_score")
            i_s2 = hdr.index("SRR30002063_score")
            i_b1 = hdr.index("SRR30002062_bound")
            i_b2 = hdr.index("SRR30002063_bound")
            for line in f:
                p = line.rstrip("\n").split("\t")
                if p[i_b1] == "1" and p[i_b2] == "1":
                    ch = p[i_chr]
                    if ch not in AUTO:
                        continue
                    sc = 0.5 * (float(p[i_s1]) + float(p[i_s2]))
                    key = (ch, int(p[i_s]), int(p[i_e]))
                    n_dual_rows += 1
                    prev = best_by_coord.get(key)
                    if prev is None or sc > prev:
                        best_by_coord[key] = sc

    print(f"Scanned {n_files} overview files: {n_dual_rows:,} dual-bound autosomal rows -> {len(best_by_coord):,} unique coords", flush=True)
    items = [(sc, ch, s, e) for (ch, s, e), sc in best_by_coord.items()]
    items.sort(key=lambda x: x[0], reverse=True)

    # Full dual-bound union (autosomes) for reference
    full_iv: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for _, ch, s, e in items:
        full_iv[ch].append((s, e))
    full_raw, n_full_raw, bp_full_raw = merge_intervals(full_iv)
    full_fp10, n_full_fp10, bp_full_fp10 = pad_and_merge(full_raw, 10)
    write_bed(out / "cFOOT_dual_bound.raw.bed3", full_raw)
    write_bed(out / "cFOOT_dual_bound.FP10.bed3", full_fp10)

    # Score-matched to FOODIE FPraw and FOODIE FP10
    thr_raw, m_raw, n_m_raw, bp_m_raw = binary_search_threshold(items, TARGET_FPRAW_BP, pad=0)
    thr_fp10, m_fp10, n_m_fp10, bp_m_fp10 = binary_search_threshold(items, TARGET_FP10_BP, pad=10)
    write_bed(out / "cFOOT_matched_FOODIE.raw.bed3", m_raw)
    write_bed(out / "cFOOT_matched_FOODIE.FP10.bed3", m_fp10)

    # Also build exact top-score raw-matched padded to FP10 just to check sensitivity
    manifest = {
        "n_overview_files": n_files,
        "n_dual_bound_rows": n_dual_rows,
        "n_unique_dual_bound_coords": len(items),
        "score_definition": "0.5 * (SRR30002062_score + SRR30002063_score), restricted to both bound==1, autosomes chr1-22",
        "dual_bound_raw": {"n_merged": n_full_raw, "bp": bp_full_raw},
        "dual_bound_FP10": {"n_merged": n_full_fp10, "bp": bp_full_fp10},
        "matched_FOODIE_raw": {"target_bp": TARGET_FPRAW_BP, "score_cutoff": thr_raw, "n_merged": n_m_raw, "bp": bp_m_raw},
        "matched_FOODIE_FP10": {"target_bp": TARGET_FP10_BP, "score_cutoff": thr_fp10, "n_merged": n_m_fp10, "bp": bp_m_fp10},
    }
    (out / "matched_cfoot_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("DONE", json.dumps(manifest), flush=True)


if __name__ == "__main__":
    main()
