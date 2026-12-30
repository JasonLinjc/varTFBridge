#!/usr/bin/env python3
"""Corrected summarizer for the exploratory 911-track AlphaGenome 2 K562 CHIP_TF screen
on 8 AG1-accessibility-stable prioritized S2 variants without a qualifying TF assignment.

Incorporates all independent Codex and Claude Code review corrections:
- 21-bp deletion (not 22-bp) for rs533217053 (removes 21/28 = 75% of K562_fp_0039940; SNV outside deleted span)
- Exact CHIP_TF bin intervals and widths (512 bp vs 640 bp in initial screen; matched 512-bp + off-phase +64-bp rescore)
- Upstream original centered motif assignments from K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz
- Observed-only ATAC & DNASE primary reporting (separating imputed_supported)
- Non-specificity / broad-loss diagnostics (97.9% obs both-down; median; SNV vs DEL threshold asymmetry; target-collapsed counts)
- ENCODE K562 HOT baseline (n_targets / 310)
- Fixed PWM status separating monomer floor-verified, JASPAR_present_floor_unknown, composite-only, HOCOMOCO_only, and non-DNA-binding cofactors
- Authoritative TCF3 alias mapping (HOCOMOCO TFE2.H14CORE.0.PS.A) and display-name preservation
- Full three-gene target retention (DNAL1;ELMSAN1;PNMA1; HGNC MIDEAS (ELMSAN1))
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

# Known curated aliases where HOCOMOCO IDs differ from HGNC symbols
HOCOMOCO_ALIAS_MAP = {
    "TFE2": "TCF3",
    "ANDR": "AR",
    "GCR": "NR3C1",
    "PRGR": "PGR",
    "MCR": "NR3C2",
    "ESR1": "ESR1",
    "NFKB1": "NFKB1",
    "HTF4": "TCF12",
}

NON_SEQUENCE_SPECIFIC_COFACTORS = {
    "EP300", "CREBBP", "CBFA2T3", "CBFA2T2", "RUNX1T1",
    "POLR2A", "POLR2G", "POLR2B", "POLR2AphosphoS5", "POLR2AphosphoS2",
    "CCNT2", "SUPT5H", "TAF1", "ARID1B", "DPF2", "TBL1XR1",
    "RBFOX2", "AGO1", "AGO2", "RNF2", "RAD51", "L3MBTL2", "PHF8",
    "ZMIZ1", "PML", "HCFC1", "TOE1", "EZH2phosphoT487", "HDAC2", "HDAC1",
    "BRCA1", "TRIM28", "CHD1", "CHD2", "SMARCA4", "SMARCC1", "SMARCC2",
}


def canonical_tf(raw: str) -> str:
    s = (raw or "").strip()
    s = re.sub(r"^(?:3xFLAG|FLAG|eGFP|GFP|HA|V5|MYC)[-_]", "", s, flags=re.IGNORECASE)
    s = re.sub(r"-human$", "", s, flags=re.IGNORECASE)
    s = re.sub(r"\(var\.\d+\)$", "", s, flags=re.IGNORECASE)
    up = s.strip().upper()
    return HOCOMOCO_ALIAS_MAP.get(up, up)


def parse_jaspar_meme(path: Path) -> tuple[set[str], set[str], dict[str, list[str]]]:
    """Return (monomer_tfs, composite_only_tfs, tf_to_profiles)."""
    monomers: set[str] = set()
    composites: set[str] = set()
    tf_profiles: dict[str, list[str]] = defaultdict(list)
    with path.open("rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("MOTIF "):
                continue
            parts = line.strip().split()
            if len(parts) < 3:
                continue
            acc = parts[1]
            name = " ".join(parts[2:])
            if "::" in name:
                for token in name.split("::"):
                    c = canonical_tf(token)
                    if c:
                        composites.add(c)
                        tf_profiles[c].append(f"{acc}:{name}")
            else:
                c = canonical_tf(name)
                if c:
                    monomers.add(c)
                    tf_profiles[c].append(f"{acc}:{name}")
    composite_only = composites - monomers
    return monomers, composite_only, tf_profiles


def parse_hocomoco_meme(path: Path) -> set[str]:
    tfs: set[str] = set()
    with path.open("rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("MOTIF "):
                continue
            parts = line.strip().split()
            if len(parts) < 2:
                continue
            sym = parts[1].split(".")[0]
            c = canonical_tf(sym)
            if c:
                tfs.add(c)
    return tfs


def parse_jaspar_floors(path: Path) -> tuple[dict[str, dict[str, object]], dict[str, dict[str, object]]]:
    """Separate monomer floors from composite floors (table covers widths 4-10 bp only)."""
    mono_info: dict[str, dict[str, object]] = {}
    comp_info: dict[str, dict[str, object]] = {}
    with path.open("rt", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            attainable = row["threshold_attainable"].strip().lower() == "true"
            width = int(row["width"])
            min_p = float(row["minimum_FIMO_P"])
            is_comp = "::" in row["TF"]
            target_dict = comp_info if is_comp else mono_info
            for token in row["TF"].split("::"):
                c = canonical_tf(token)
                if not c:
                    continue
                cur = target_dict.setdefault(
                    c,
                    {"any_attainable": False, "min_width": width, "best_min_p": min_p, "profiles": []},
                )
                if attainable:
                    cur["any_attainable"] = True
                if width < int(cur["min_width"]):
                    cur["min_width"] = width
                if min_p < float(cur["best_min_p"]):
                    cur["best_min_p"] = min_p
                cur["profiles"].append(f"{row['profile']}(w={width},att={attainable})")
    return mono_info, comp_info


def classify_pwm_status(
    tf_raw: str,
    tf_canon: str,
    jaspar_mono: set[str],
    jaspar_comp_only: set[str],
    hocomoco_tfs: set[str],
    mono_floors: dict[str, dict[str, object]],
    comp_floors: dict[str, dict[str, object]],
) -> tuple[str, str]:
    is_cofactor = (tf_raw in NON_SEQUENCE_SPECIFIC_COFACTORS) or (tf_canon in NON_SEQUENCE_SPECIFIC_COFACTORS)
    in_h14 = tf_canon in hocomoco_tfs
    mf = mono_floors.get(tf_canon)
    cf = comp_floors.get(tf_canon)
    has_mono = tf_canon in jaspar_mono
    has_comp = tf_canon in jaspar_comp_only or (cf is not None)

    if is_cofactor and not has_mono and not in_h14:
        return "cofactor_no_PWM", "non_DNA_binding_cofactor_or_complex_subunit;absent_JASPAR2026_H14"
    if has_mono:
        if mf is not None:
            if mf["any_attainable"]:
                return "JASPAR_monomer_attainable_P1e5", f"mono_minP={mf['best_min_p']:.2e};comp={has_comp};H14={in_h14}"
            return "JASPAR_monomer_short_floor_P1e5", f"mono_w={mf['min_width']},minP={mf['best_min_p']:.2e};comp={has_comp};H14={in_h14}"
        return "JASPAR_monomer_present_floor_unknown", f"width_gt10_or_not_in_floor_table;comp={has_comp};H14={in_h14}"
    if has_comp:
        if cf is not None and cf["any_attainable"]:
            return "JASPAR_composite_only_attainable_P1e5", f"comp_minP={cf['best_min_p']:.2e};H14={in_h14}"
        return "JASPAR_composite_only_floor_unknown", f"no_monomer_in_JASPAR2026;comp_floor_partial;H14={in_h14}"
    if in_h14:
        return "HOCOMOCO_only", "absent_JASPAR2026;present_H14CORE"
    return "no_JASPAR_or_HOCOMOCO_PWM", "absent_both_JASPAR2026_and_H14CORE"


def load_upstream_motifs(path: Path, fp_ids: set[str]) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            fid = r.get("footprint_id", "")
            if fid in fp_ids:
                out[fid] = {
                    "primary_TF": r.get("primary_TF", "NA") or "NA",
                    "primary_motif_id": r.get("primary_motif_id", "NA") or "NA",
                    "primary_motif_p_value": r.get("primary_motif_p_value", "NA") or "NA",
                }
    return out


def scan_encode_current_peaks(gz_path: Path, targets: list[dict[str, object]]) -> tuple[dict[str, dict[str, list[str]]], int]:
    by_chrom: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    for t in targets:
        by_chrom[str(t["chrom"])].append((str(t["safe_id"]), int(t["fp_start0"]), int(t["fp_end0"])))
    exact_fp: dict[str, dict[str, list[str]]] = {str(t["safe_id"]): defaultdict(list) for t in targets}
    all_targets: set[str] = set()
    with gzip.open(gz_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            tf = canonical_tf(parts[3])
            all_targets.add(tf)
            qlist = by_chrom.get(parts[0])
            if not qlist:
                continue
            s0, e0 = int(parts[1]), int(parts[2])
            acc = f"{parts[4]}:{parts[5]}" if len(parts) >= 6 else "NA"
            for sid, fp_s, fp_e in qlist:
                if s0 < fp_e and e0 > fp_s:
                    exact_fp[sid][tf].append(acc)
    return exact_fp, len(all_targets)


def scan_ucsc_k562_peaks(bed_path: Path, targets: list[dict[str, object]]) -> dict[str, set[str]]:
    by_chrom: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    for t in targets:
        by_chrom[str(t["chrom"])].append((str(t["safe_id"]), int(t["fp_start0"]), int(t["fp_end0"])))
    exact_fp: dict[str, set[str]] = {str(t["safe_id"]): set() for t in targets}
    with bed_path.open("rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            qlist = by_chrom.get(parts[0])
            if not qlist:
                continue
            s0, e0 = int(parts[1]), int(parts[2])
            tf = canonical_tf(parts[3])
            for sid, fp_s, fp_e in qlist:
                if s0 < fp_e and e0 > fp_s:
                    exact_fp[sid].add(tf)
    return exact_fp


def sign_stability(vals: list[float]) -> str:
    if all(v > 0 for v in vals):
        return "all_gain"
    if all(v < 0 for v in vals):
        return "all_loss"
    if all(v == 0 for v in vals):
        return "all_zero"
    return "mixed"


def pearson(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    if n < 2:
        return float("nan")
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    dy = math.sqrt(sum((y - my) ** 2 for y in ys))
    return num / (dx * dy) if dx > 0 and dy > 0 else float("nan")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dir", type=Path, default=Path("reports/motif_negative_ag2_chiptf_20261221"))
    parser.add_argument("--encode-current", type=Path, default=Path("data/TF_ChIP/ENCODE_K562_TF_ChIP_current_20260907_GRCh38/K562.ENCODE.TF_ChIP.latest.GRCh38.peaks.bed.gz"))
    parser.add_argument("--ucsc-k562", type=Path, default=Path("data/TF_ChIP/encRegTfbsClusteredWithCells.K562.hg38.bed"))
    parser.add_argument("--jaspar-meme", type=Path, default=Path("data/JASPAR_MEME/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt"))
    parser.add_argument("--hocomoco-meme", type=Path, default=Path("data/JASPAR_MEME/H14CORE_meme_format.meme"))
    parser.add_argument("--jaspar-floors", type=Path, default=Path("reports/foodie23_hocomoco_jaspar_20261120/jaspar_profile_floors.tsv"))
    parser.add_argument("--upstream-motifs", type=Path, default=Path("results/FOODIE260818_footprint_TF_motif_assignments/K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz"))
    args = parser.parse_args()

    out_dir = args.dir
    raw_dir = out_dir / "raw"
    targets: list[dict[str, object]] = json.loads((out_dir / "targets.json").read_text(encoding="utf-8"))
    assert len(targets) == 8

    jaspar_mono, jaspar_comp_only, _ = parse_jaspar_meme(args.jaspar_meme)
    hocomoco_tfs = parse_hocomoco_meme(args.hocomoco_meme)
    mono_floors, comp_floors = parse_jaspar_floors(args.jaspar_floors)
    upstream_motifs = load_upstream_motifs(args.upstream_motifs, {str(t["fp_id"]) for t in targets})
    encode_fp, n_encode_panel_tfs = scan_encode_current_peaks(args.encode_current, targets)
    ucsc_fp = scan_ucsc_k562_peaks(args.ucsc_k562, targets)

    acc_rows: list[dict[str, object]] = []
    top_rows: list[dict[str, object]] = []
    fp_summary_rows: list[dict[str, object]] = []
    chiptf_by_rsid: dict[str, dict[str, dict[str, object]]] = {}

    for t in targets:
        rsid = str(t["rsid"])
        sid = str(t["safe_id"])
        pos = int(t["pos"])
        ref, alt = str(t["ref"]), str(t["alt"])
        indel_delta = len(alt) - len(ref)
        if indel_delta == 0:
            vtype_label = "SNV"
        elif indel_delta < 0:
            vtype_label = f"{abs(indel_delta)}bp_del"
        else:
            vtype_label = f"{indel_delta}bp_ins"

        # Actual shift=0 CHIP_TF bin width
        left0 = ((pos - 1) // 128) * 128 + 64 - 1_048_576 // 2
        lo, hi = pos - 251, pos + 250
        u0 = (lo - left0) // 128
        v0 = (hi - left0 + 127) // 128
        chip_start0, chip_end0 = left0 + u0 * 128, left0 + v0 * 128
        chip_width_bp = chip_end0 - chip_start0

        shifts = (0, -128, 128)
        grouped: dict[tuple[str, str, str], dict[int, dict[str, str]]] = defaultdict(dict)
        for sh in shifts:
            p = raw_dir / f"{sid}_shift{sh:+d}.tsv"
            with p.open("rt", encoding="utf-8", newline="") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    key = (r["assay"], r["window"], r["track"])
                    grouped[key][sh] = r

        ag1_dir = "loss" if "loss" in str(t["ag1_interp"]) else "gain"
        acc_obs_summary: dict[str, str] = {}
        for assay in ("DNASE", "ATAC"):
            for win in ("raw_FOODIE", "variant_501bp"):
                tracks_all = [k for k in grouped if k[0] == assay and k[1] == win]
                tracks_obs = [k for k in tracks_all if grouped[k][0]["imputation_mode"] == "observed"]
                assert tracks_obs, f"No observed tracks for {rsid} {assay} {win}"
                obs_means = {sh: mean(float(grouped[k][sh]["log2_1p_alt_minus_ref"]) for k in tracks_obs) for sh in shifts}
                all_means = {sh: mean(float(grouped[k][sh]["log2_1p_alt_minus_ref"]) for k in tracks_all) for sh in shifts}
                stab_obs = sign_stability([obs_means[-128], obs_means[0], obs_means[128]])
                concordant_obs = (stab_obs == f"all_{ag1_dir}")
                if win == "variant_501bp":
                    acc_obs_summary[assay] = f"{obs_means[0]:+.4f}({stab_obs})"
                acc_rows.append(
                    {
                        "rsid": rsid,
                        "tier": t["tier"],
                        "trait": t["trait"],
                        "variant_hg38": t["variant_hg38"],
                        "variant_type": vtype_label,
                        "fp_id": t["fp_id"],
                        "assay": assay,
                        "window": win,
                        "n_observed_tracks": len(tracks_obs),
                        "n_total_tracks": len(tracks_all),
                        "ag2_obs_log2_shift0": f"{obs_means[0]:+.6f}",
                        "ag2_obs_log2_min": f"{min(obs_means.values()):+.6f}",
                        "ag2_obs_log2_max": f"{max(obs_means.values()):+.6f}",
                        "ag2_obs_shift_stability": stab_obs,
                        "ag2_all_log2_shift0_sensitivity": f"{all_means[0]:+.6f}",
                        "ag1_primary": t["ag1_dnase"] if assay == "DNASE" else t["ag1_atac"],
                        "ag1_direction": ag1_dir,
                        "ag2_obs_vs_ag1_concordant_3shift": str(concordant_obs),
                    }
                )

        # All 911 CHIP_TF tracks
        chip_tracks: list[dict[str, object]] = []
        track_map: dict[str, dict[str, object]] = {}
        enc_fp_map = encode_fp[sid]
        uc_fp_set = ucsc_fp[sid]
        for (assay, win, trk), sh_dict in grouped.items():
            if assay != "CHIP_TF":
                continue
            r0 = sh_dict[0]
            l_m = float(sh_dict[-128]["log2_1p_alt_minus_ref"])
            l_0 = float(r0["log2_1p_alt_minus_ref"])
            l_p = float(sh_dict[128]["log2_1p_alt_minus_ref"])
            stab = sign_stability([l_m, l_0, l_p])
            tf_display = r0["tf_symbol"]
            tf_can = canonical_tf(tf_display)
            pwm_cat, pwm_det = classify_pwm_status(tf_display, tf_can, jaspar_mono, jaspar_comp_only, hocomoco_tfs, mono_floors, comp_floors)
            is_seq_spec = not ((tf_display in NON_SEQUENCE_SPECIFIC_COFACTORS) or (tf_can in NON_SEQUENCE_SPECIFIC_COFACTORS))
            rec = {
                "rsid": rsid,
                "tier": t["tier"],
                "trait": t["trait"],
                "fp_id": t["fp_id"],
                "tf_display": tf_display,
                "tf_canonical": tf_can,
                "sequence_specific_TF_flag": str(is_seq_spec),
                "track": trk,
                "imputation_mode": r0["imputation_mode"],
                "chiptf_window_bp_shift0": chip_width_bp,
                "chiptf_interval_bed_shift0": f"{t['chrom']}:{chip_start0}-{chip_end0}",
                "ref_sum_shift0": float(r0["ref_sum"]),
                "alt_sum_shift0": float(r0["alt_sum"]),
                "log2_shift0": l_0,
                "log2_min": min(l_m, l_0, l_p),
                "log2_max": max(l_m, l_0, l_p),
                "shift_stability": stab,
                "measured_ENCODE_current_fp": tf_can in enc_fp_map,
                "ENCODE_current_fp_accessions": ";".join(sorted(set(enc_fp_map.get(tf_can, [])))) or "NA",
                "measured_UCSC_K562_fp": tf_can in uc_fp_set,
                "pwm_status": pwm_cat,
                "pwm_detail": pwm_det,
            }
            chip_tracks.append(rec)
            track_map[trk] = rec
        chiptf_by_rsid[rsid] = track_map

        stable_obs = sorted(
            [x for x in chip_tracks if x["imputation_mode"] == "observed" and x["shift_stability"] in ("all_gain", "all_loss")],
            key=lambda x: abs(float(x["log2_shift0"])),
            reverse=True,
        )
        # Collapse technical replicates by canonical TF (mean log2_shift0)
        by_tf: dict[str, list[dict[str, object]]] = defaultdict(list)
        for x in stable_obs:
            by_tf[str(x["tf_canonical"])].append(x)
        collapsed_obs = []
        for tfc, recs in by_tf.items():
            mean_l = mean(float(r["log2_shift0"]) for r in recs)
            collapsed_obs.append(
                {
                    "tf_display": recs[0]["tf_display"],
                    "tf_canonical": tfc,
                    "n_tracks": len(recs),
                    "mean_log2": mean_l,
                    "encFP": any(r["measured_ENCODE_current_fp"] for r in recs),
                    "ucscFP": any(r["measured_UCSC_K562_fp"] for r in recs),
                    "pwm_status": recs[0]["pwm_status"],
                    "seq_spec": recs[0]["sequence_specific_TF_flag"],
                }
            )
        collapsed_obs.sort(key=lambda r: abs(float(r["mean_log2"])), reverse=True)

        for idx, x in enumerate(stable_obs[:25], start=1):
            top_rows.append(
                {
                    "rsid": rsid,
                    "tier": t["tier"],
                    "trait": t["trait"],
                    "fp_id": t["fp_id"],
                    "rank_observed_stable": idx,
                    "tf_display": x["tf_display"],
                    "tf_canonical": x["tf_canonical"],
                    "sequence_specific_TF_flag": x["sequence_specific_TF_flag"],
                    "track": x["track"],
                    "chiptf_window_bp_shift0": chip_width_bp,
                    "ref_sum_shift0": f"{float(x['ref_sum_shift0']):.3f}",
                    "alt_sum_shift0": f"{float(x['alt_sum_shift0']):.3f}",
                    "log2_shift0": f"{float(x['log2_shift0']):+.6f}",
                    "log2_min": f"{float(x['log2_min']):+.6f}",
                    "log2_max": f"{float(x['log2_max']):+.6f}",
                    "shift_stability": x["shift_stability"],
                    "measured_ENCODE_current_fp": str(x["measured_ENCODE_current_fp"]),
                    "measured_UCSC_K562_fp": str(x["measured_UCSC_K562_fp"]),
                    "ENCODE_current_fp_accessions": x["ENCODE_current_fp_accessions"],
                    "pwm_status": x["pwm_status"],
                    "pwm_detail": x["pwm_detail"],
                }
            )

        up = upstream_motifs.get(str(t["fp_id"]), {"primary_TF": "NA", "primary_motif_id": "NA", "primary_motif_p_value": "NA"})
        enc_pct = 100.0 * len(enc_fp_map) / n_encode_panel_tfs
        top_str = "; ".join(
            f"{r['tf_display']}({float(r['mean_log2']):+.2f},n={r['n_tracks']},enc={r['encFP']},pwm={r['pwm_status']})"
            for r in collapsed_obs[:6]
        )
        fp_summary_rows.append(
            {
                "rsid": rsid,
                "tier": t["tier"],
                "trait": t["trait"],
                "variant_hg38": t["variant_hg38"],
                "variant_type": vtype_label,
                "fp_id": t["fp_id"],
                "fp_coords_bed0": f"{t['chrom']}:{t['fp_start0']}-{t['fp_end0']}",
                "fp_width_bp": int(t["fp_end0"]) - int(t["fp_start0"]),
                "chiptf_interval_bed_shift0": f"{t['chrom']}:{chip_start0}-{chip_end0}",
                "chiptf_width_bp_shift0": chip_width_bp,
                "upstream_primary_motif_TF": up["primary_TF"],
                "upstream_primary_motif_id": up["primary_motif_id"],
                "upstream_primary_motif_p": up["primary_motif_p_value"],
                "expressed_genes": t["expressed_genes"],
                "ag1_interp": t["ag1_interp"],
                "ag2_obs_dnase_501": acc_obs_summary["DNASE"],
                "ag2_obs_atac_501": acc_obs_summary["ATAC"],
                "n_ENCODE_current_fp_targets": len(enc_fp_map),
                "ENCODE_panel_n_targets": n_encode_panel_tfs,
                "ENCODE_fp_target_pct_of_panel": f"{enc_pct:.1f}%",
                "n_UCSC_K562_fp_targets": len(uc_fp_set),
                "top6_observed_targets_collapsed": top_str,
            }
        )

    # Load matched 512-bp + off-phase +64-bp rescore summary if available
    matched_path = out_dir / "matched_512bp_chr14_pair" / "summary.json"
    matched_summary = json.loads(matched_path.read_text(encoding="utf-8")) if matched_path.exists() else None

    # Pair stats from initial screen
    snv_map = chiptf_by_rsid["rs59939420"]
    del_map = chiptf_by_rsid["rs533217053"]
    shared = sorted(set(snv_map) & set(del_map))
    obs_shared = [k for k in shared if snv_map[k]["imputation_mode"] == "observed"]
    xs_all = [float(snv_map[k]["log2_shift0"]) for k in shared]
    ys_all = [float(del_map[k]["log2_shift0"]) for k in shared]
    xs_obs = [float(snv_map[k]["log2_shift0"]) for k in obs_shared]
    ys_obs = [float(del_map[k]["log2_shift0"]) for k in obs_shared]

    pair_stats = {
        "initial_screen_geometry_note": "rs59939420=512bp [73741376,73741888) vs rs533217053=640bp [73741376,73742016); see matched_512bp_chr14_pair/summary.json for identical-bin comparison",
        "n_shared_tracks": len(shared),
        "n_observed_tracks": len(obs_shared),
        "pearson_all_911": round(pearson(xs_all, ys_all), 6),
        "pearson_observed_329": round(pearson(xs_obs, ys_obs), 6),
        "frac_neg_all_snv": round(sum(x < 0 for x in xs_all) / len(xs_all), 4),
        "frac_neg_all_del": round(sum(y < 0 for y in ys_all) / len(ys_all), 4),
        "frac_both_all_loss_obs": round(
            sum(snv_map[k]["shift_stability"] == "all_loss" and del_map[k]["shift_stability"] == "all_loss" for k in obs_shared) / len(obs_shared),
            4,
        ),
        "n_both_all_loss_obs": sum(snv_map[k]["shift_stability"] == "all_loss" and del_map[k]["shift_stability"] == "all_loss" for k in obs_shared),
        "median_log2_all_snv": round(median(xs_all), 6),
        "median_log2_all_del": round(median(ys_all), 6),
        "median_log2_obs_snv": round(median(xs_obs), 6),
        "median_log2_obs_del": round(median(ys_obs), 6),
        "n_obs_abs030_snv": sum(abs(x) >= 0.30 for x in xs_obs),
        "n_obs_abs030_del": sum(abs(y) >= 0.30 for y in ys_obs),
        "n_both_all_loss_obs_abs030_tracks": sum(
            snv_map[k]["shift_stability"] == "all_loss"
            and del_map[k]["shift_stability"] == "all_loss"
            and min(abs(float(snv_map[k]["log2_shift0"])), abs(float(del_map[k]["log2_shift0"]))) >= 0.30
            for k in obs_shared
        ),
        "n_both_all_loss_obs_abs030_distinct_targets": len(
            {
                snv_map[k]["tf_canonical"]
                for k in obs_shared
                if snv_map[k]["shift_stability"] == "all_loss"
                and del_map[k]["shift_stability"] == "all_loss"
                and min(abs(float(snv_map[k]["log2_shift0"])), abs(float(del_map[k]["log2_shift0"]))) >= 0.30
            }
        ),
    }

    def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
        with path.open("wt", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)

    write_tsv(out_dir / "all_variants_accessibility_ag2_vs_ag1_v2.tsv", acc_rows)
    write_tsv(out_dir / "top25_chiptf_observed_per_variant_v2.tsv", top_rows)
    write_tsv(out_dir / "footprint_summary_v2.tsv", fp_summary_rows)
    (out_dir / "chr14_pair_stats_v2.json").write_text(json.dumps(pair_stats, indent=2) + "\n", encoding="utf-8")

    # Write corrected Chinese report
    lines = [
        "# 8 个 AG1 可及性稳定、无合格 TF 指派优先位点的 AlphaGenome 2 探索性 `CHIP_TF` 筛查报告（Codex + Claude Code 复审修正版 v2）",
        "",
        "## 1. 质控、选择条件与科学边界",
        "",
        "- **精确选择条件**：来自 `Supplementary_Table_S2_K562_44_prioritized.tsv` 中 `usable_TFs == NA` 且 `AG_accessibility_interpretation` 为 `both_context_stable_loss/gain` 的 8 个位点（5 个 `pending_TF_hypothesis` SNV + 3 个 `pending_non_SNV` indel，分布于 7 个足迹；S2 中另外 5 个 `usable_TFs == NA` 位点因 AG1 不一致被排除）。由于按 AG1 可及性稳定筛选，AG2 与 AG1 的方向比较属于**条件化比较**，不能称为无偏复现。",
        "- **并非“完全无 motif”**：上游原始居中 motif 指派表（`K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz`）显示，7 个足迹中有 6 个具有原始居中 motif（如 `K562_fp_0039940` 原始主 motif 为 `ZNF16` `MA1654.2`，`P = 3.69×10⁻⁶`，跨足迹边界且不覆盖 SNV `rs59939420`，但与缺失区部分重叠）。",
        "- **API 确定性检验**：`reference_repeat.json` 显示 `ATAC`、`DNASE` 及全部 911 条 `CHIP_TF`（329 `observed` / 582 `imputed_exploratory`）重复请求 `max_abs_delta = 0.0`（仅反映服务端确定性）。",
        "- **分辨率与可及性口径**：主报告仅使用 `observed`-only 轨道（ATAC 仅取 `paired-ended`，剔除 `imputed_supported` 的 `single-ended` 轨道；DNASE 2 条均为 `observed`）。`CHIP_TF` 输出分辨率为 **128 bp**，从未在 28 bp 足迹分辨率下评估。",
        "- **科学边界**：本报告仅记录元素级（element-level）预测扰动敏感度与区域性 ENCODE ChIP-seq 靶标重叠对照；**不**构成直接 DNA 结合、等位基因特异性结合、完整复合物组装或靶基因因果归属的证明。",
        "",
        "## 2. 8 个位点总览（v2：含上游原始 motif、精确 bin 宽度、`observed`-only 可及性）",
        "",
        "| 位点 (Tier/Trait) | 类型 / 足迹 (宽 bp) | `CHIP_TF` bin 宽 (shift=0) | 上游原始主 motif (`P`) | AG2 `observed` 501bp DNASE / ATAC (vs AG1) | ENCODE 当前峰靶标数 / 310 (占比) | UCSC 靶标数 | AG2 `observed` Top 折叠靶标 (均 log2) |",
        "| --- | --- | ---: | --- | --- | --- | ---: | --- |",
    ]
    for r in fp_summary_rows:
        lines.append(
            f"| `{r['rsid']}` ({r['tier']} / {r['trait']}) | {r['variant_type']} / `{r['fp_id']}` ({r['fp_width_bp']}) | {r['chiptf_width_bp_shift0']} | `{r['upstream_primary_motif_TF']}` (`{r['upstream_primary_motif_p']}`) | AG1={r['ag1_interp']}; DNASE `{r['ag2_obs_dnase_501']}`, ATAC `{r['ag2_obs_atac_501']}` | {r['n_ENCODE_current_fp_targets']}/{r['ENCODE_panel_n_targets']} ({r['ENCODE_fp_target_pct_of_panel']}) | {r['n_UCSC_K562_fp_targets']} | {r['top6_observed_targets_collapsed']} |"
        )

    lines.extend(
        [
            "",
            "## 3. `K562_fp_0039940` 邻近双变异探索性比较：`rs59939420` (SNV) vs `rs533217053` (**21-bp 缺失**)",
            "",
            "- **几何与遗传事实修正**：`rs533217053`（`chr14:73741642:CGCTCCTCTGCAGGCTTCCGCA>C`）为 **21-bp 缺失**，删除了 28-bp 足迹 `K562_fp_0039940`（`chr14:73741635-73741663`）的 **21/28（75%）**；SNV `rs59939420`（`chr14:73741638`）位于缺失区之外（相距 4 bp）。两者遗传证据不同（`rs59939420`：HLSRP, FINEMAP 0.804, SuSiE NA, Tier1B；`rs533217053`：MCH, FINEMAP 0.9999, SuSiE 0.997, fixed-only rescue, Tier2A），且两者候选靶基因均保留为 **`DNAL1;ELMSAN1;PNMA1`**（HGNC: `MIDEAS` [别名 `ELMSAN1`]；`supported_chain = False`，无 coloc/rE2G 因果归属证据）。",
            f"- **广谱衰减诊断（初始筛查：SNV 512 bp vs 缺失 640 bp）**：329 条 `observed` 轨道中 **{pair_stats['n_both_all_loss_obs']}/{pair_stats['n_observed_tracks']}（{100*pair_stats['frac_both_all_loss_obs']:.1f}%）** 在两个变异上均呈 3-shift 一致下降；全部 911 条中 SNV 负值比例 {100*pair_stats['frac_neg_all_snv']:.1f}%、缺失 {100*pair_stats['frac_neg_all_del']:.1f}%。中位 `log2` 变化：SNV **`{pair_stats['median_log2_obs_snv']:+.4f}`**，缺失 **`{pair_stats['median_log2_obs_del']:+.4f}`**；达到 `|log2| >= 0.30` 的 `observed` 轨道数为 SNV **`{pair_stats['n_obs_abs030_snv']}/329`** vs 缺失 **`{pair_stats['n_obs_abs030_del']}/329`**（交集 **6 条轨道 = 5 个不同靶标**，`TAL1` 占 2 条）。`r = {pair_stats['pearson_all_911']:.4f}`（全部）/ `{pair_stats['pearson_observed_329']:.4f}`（`observed`）主要反映**共享的元素级染色质可及性衰减轴**，而非 TF 特异性。",
            "- **ENCODE 区域背景**：该 28-bp 足迹上 310 个当前 ENCODE 靶标中有 **69 个（22.3%）** 具有重叠峰，属于高密度 HOT 区域；`TCF3` 未包含在该 310-TF 面板中（`False` 表示未检测），`GATA1` 有峰文件但无重叠峰。",
            "",
        ]
    )

    if matched_summary:
        lines.append("### 3.1 相同 512-bp `CHIP_TF` bin 与错相 `+64 bp` 复核（消除 512 vs 640 bp 几何差异）")
        lines.append("")
        lines.append("| 相位 shift | 统一评分窗口 (BED, 512 bp) | 最大 REF 差值 | `r` (全 911) | `r` (`observed` 329) | 双负比例 (`obs`) | 中位 log2 (SNV / DEL) | `observed` DNASE (SNV / DEL) | `observed` ATAC (SNV / DEL) |")
        lines.append("| --- | --- | ---: | ---: | ---: | ---: | --- | --- | --- |")
        for k in ("shift_+0", "shift_+64"):
            st = matched_summary["matched_bin_stats"][k]
            w = st["scored_window"]
            dn = st["accessibility_observed_only"]["DNASE"]
            at = st["accessibility_observed_only"]["ATAC"]
            lines.append(
                f"| `{k}` | `chr14:{w[0]}-{w[1]}` | `{st['max_abs_ref_diff_chiptf']}` | `{st['pearson_all_911']:.4f}` | `{st['pearson_observed_329']:.4f}` | `{100*st['frac_both_neg_obs']:.1f}%` | `{st['median_obs_snv']:+.4f}` / `{st['median_obs_del']:+.4f}` | `{dn['snv_mean_log2']:+.4f}` / `{dn['del_mean_log2']:+.4f}` | `{at['snv_mean_log2']:+.4f}` / `{at['del_mean_log2']:+.4f}` |"
            )
        lines.append("")

    lines.extend(
        [
            "## 4. 关键局限与后续定位",
            "",
            "- 其余 6 个位点中，`rs2952293` 出现可及性下降（DNASE `-0.0381`, ATAC `-0.0342`）而 Top 敏感因子全部上升（`MAX +0.17`, `L3MBTL2 +0.16`, `E2F6 +0.14`）的方向张力，保留为未解析的探索性假设（如抑制性复合物可能）。",
            "- 按 Codex 与 Claude Code 共同建议：本分析仅作为 **Supplementary Table + Discussion 一小段克制陈述**，**不**改变既有 TF–footprint–gene 优先级，**不**部署 Chromnitron HPC。",
        ]
    )

    (out_dir / "review_zh_v2.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("Wrote v2 corrected summary tables and review_zh_v2.md cleanly.")


if __name__ == "__main__":
    main()
