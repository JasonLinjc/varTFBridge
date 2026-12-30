#!/usr/bin/env python3
"""Rescore rs59939420 (SNV) and rs533217053 (21-bp del) on identical 512-bp CHIP_TF bins plus an off-phase (+64 bp) shift."""

from __future__ import annotations

import csv
import hashlib
import importlib.metadata
import json
import math
import os
import re
import time
from pathlib import Path

if "HTTPS_PROXY" in os.environ and "https_proxy" not in os.environ:
    os.environ["https_proxy"] = os.environ["HTTPS_PROXY"]
    os.environ.setdefault("http_proxy", os.environ.get("HTTP_PROXY", os.environ["HTTPS_PROXY"]))
    os.environ.setdefault("grpc_proxy", os.environ["HTTPS_PROXY"])

import grpc
import numpy as np
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client

LENGTH = 1_048_576
CONDITION = "EFO:0002067"
ASSAYS = ("ATAC", "DNASE", "CHIP_TF")
CHROM = "chr14"
# Shared reference anchor centered on K562_fp_0039940 [73741635, 73741663)
ANCHOR_POS = 73_741_638
# 4 identical 128-bp bins for phase shift=0 -> [73741376, 73741888) (512 bp)
# 4 identical 128-bp bins for phase shift=+64 -> [73741440, 73741952) (512 bp)
SHARED_WINDOWS = {
    0: (73_741_376, 73_741_888),
    64: (73_741_440, 73_741_952),
}
VARIANTS = [
    ("rs59939420", 73_741_638, "C", "A"),
    ("rs533217053", 73_741_642, "CGCTCCTCTGCAGGCTTCCGCA", "C"),
]


def retry_call(fn, *args, **kwargs):
    for attempt in range(5):
        try:
            return fn(*args, **kwargs)
        except grpc.RpcError as exc:
            transient = (
                grpc.StatusCode.UNAVAILABLE,
                grpc.StatusCode.RESOURCE_EXHAUSTED,
                grpc.StatusCode.DEADLINE_EXCEEDED,
            )
            if attempt == 4 or exc.code() not in transient:
                raise
            wait_s = 3 * (attempt + 1)
            print(f"Transient gRPC {exc.code()}; retrying in {wait_s}s...", flush=True)
            time.sleep(wait_s)


def parse_tf_symbol(meta: dict[str, object]) -> str:
    tf = str(meta.get("transcription_factor", "") or "").strip()
    if tf:
        return tf
    name = str(meta.get("name", "") or "")
    m = re.search(r"ChIP-seq-[^-]+-([A-Za-z0-9_.\-]+?)-(?:paired|single)-ended", name)
    return m.group(1) if m else name


def make_interval(shift: int) -> genome.Interval:
    start = ((ANCHOR_POS - 1) // 128) * 128 + 64 - LENGTH // 2 + shift
    return genome.Interval(CHROM, start, start + LENGTH)


def main() -> None:
    out = Path("reports/motif_negative_ag2_chiptf_20261221/matched_512bp_chr14_pair")
    out.mkdir(parents=True, exist_ok=True)
    api_key = Path("ALPHA_GENOME_API_KEY").read_text(encoding="utf-8").strip()
    client = dna_client.create(api_key, model_version=dna_client.ModelVersion.ALL_FOLDS, timeout=120.0)
    outputs = [dna_client.OutputType[a] for a in ASSAYS]

    contexts: list[dict[str, object]] = []
    for rsid, pos, ref, alt in VARIANTS:
        variant = genome.Variant(CHROM, pos, ref, alt, name=rsid)
        for shift, (win_lo, win_hi) in SHARED_WINDOWS.items():
            interval = make_interval(shift)
            out_tsv = out / f"{rsid}_matched512_shift{shift:+d}.tsv"
            if out_tsv.exists():
                contexts.append({"rsid": rsid, "shift": shift, "status": "resumed_existing"})
                continue
            pred = retry_call(client.predict_variant, interval, variant, requested_outputs=outputs, condition=CONDITION)
            rows: list[dict[str, object]] = []
            for assay in ASSAYS:
                a = getattr(pred.reference, assay.lower())
                b = getattr(pred.alternate, assay.lower())
                assert a.metadata.equals(b.metadata) and a.values.shape == b.values.shape
                res = int(a.resolution)
                left = int(a.interval.start)
                assert (win_lo - left) % res == 0 and (win_hi - left) % res == 0, (
                    f"Window [{win_lo},{win_hi}) not aligned to res={res} grid starting {left}"
                )
                u = (win_lo - left) // res
                v = (win_hi - left) // res
                ref_sums = np.sum(a.values[u:v], axis=0, dtype=np.float64)
                alt_sums = np.sum(b.values[u:v], axis=0, dtype=np.float64)
                assert np.isfinite(ref_sums).all() and np.isfinite(alt_sums).all()
                records = a.metadata.to_dict("records")
                for j, meta in enumerate(records):
                    r_val = float(ref_sums[j])
                    a_val = float(alt_sums[j])
                    delta_log2 = math.log2(1.0 + a_val) - math.log2(1.0 + r_val)
                    rows.append(
                        {
                            "rsid": rsid,
                            "assay": assay,
                            "tf_symbol": parse_tf_symbol(meta) if assay == "CHIP_TF" else "NA",
                            "track": str(meta.get("name", "")),
                            "imputation_mode": str(meta.get("imputation_mode", "missing")),
                            "shift": shift,
                            "resolution": res,
                            "scored_start0": left + u * res,
                            "scored_end0": left + v * res,
                            "scored_width_bp": (v - u) * res,
                            "n_bins": v - u,
                            "ref_sum": f"{r_val:.6f}",
                            "alt_sum": f"{a_val:.6f}",
                            "log2_1p_alt_minus_ref": f"{delta_log2:+.6f}",
                        }
                    )
            with out_tsv.open("wt", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
            contexts.append(
                {
                    "rsid": rsid,
                    "shift": shift,
                    "interval_start0": interval.start,
                    "interval_end0": interval.end,
                    "scored_start0": win_lo,
                    "scored_end0": win_hi,
                    "width_bp": win_hi - win_lo,
                    "rows": len(rows),
                    "status": "completed",
                }
            )
            print(f"{rsid} shift={shift:+d} [{win_lo},{win_hi}): {len(rows)} rows", flush=True)

    # Verify exact REF equality across SNV vs DEL on matched bins & compute summary stats
    stats: dict[str, object] = {}
    for shift in (0, 64):
        def load_map(rsid: str) -> dict[tuple[str, str], dict[str, str]]:
            with (out / f"{rsid}_matched512_shift{shift:+d}.tsv").open("rt", encoding="utf-8") as fh:
                return {(r["assay"], r["track"]): r for r in csv.DictReader(fh, delimiter="\t")}

        m_snv = load_map("rs59939420")
        m_del = load_map("rs533217053")
        keys_chip = sorted(k for k in m_snv if k[0] == "CHIP_TF")
        max_ref_diff = max(abs(float(m_snv[k]["ref_sum"]) - float(m_del[k]["ref_sum"])) for k in keys_chip)
        max_rel_ref_diff = max(
            abs(float(m_snv[k]["ref_sum"]) - float(m_del[k]["ref_sum"])) / max(float(m_snv[k]["ref_sum"]), 1.0)
            for k in keys_chip
        )
        assert max_rel_ref_diff < 0.02, f"Expected near-identical REF sums on matched bins, got rel diff={max_rel_ref_diff}"

        xs_all = [float(m_snv[k]["log2_1p_alt_minus_ref"]) for k in keys_chip]
        ys_all = [float(m_del[k]["log2_1p_alt_minus_ref"]) for k in keys_chip]
        obs_keys = [k for k in keys_chip if m_snv[k]["imputation_mode"] == "observed"]
        xs_obs = [float(m_snv[k]["log2_1p_alt_minus_ref"]) for k in obs_keys]
        ys_obs = [float(m_del[k]["log2_1p_alt_minus_ref"]) for k in obs_keys]

        def corr(a: list[float], b: list[float]) -> float:
            return float(np.corrcoef(np.array(a), np.array(b))[0, 1])

        top_obs = sorted(obs_keys, key=lambda k: min(abs(float(m_snv[k]["log2_1p_alt_minus_ref"])), abs(float(m_del[k]["log2_1p_alt_minus_ref"]))), reverse=True)[:10]
        acc_obs = {}
        for assay in ("DNASE", "ATAC"):
            ak = [k for k in m_snv if k[0] == assay and m_snv[k]["imputation_mode"] == "observed"]
            acc_obs[assay] = {
                "n_observed": len(ak),
                "snv_mean_log2": round(float(np.mean([float(m_snv[k]["log2_1p_alt_minus_ref"]) for k in ak])), 6),
                "del_mean_log2": round(float(np.mean([float(m_del[k]["log2_1p_alt_minus_ref"]) for k in ak])), 6),
            }
        stats[f"shift_{shift:+d}"] = {
            "scored_window": list(SHARED_WINDOWS[shift]),
            "width_bp": 512,
            "max_abs_ref_diff_chiptf": round(max_ref_diff, 8),
            "n_chiptf_all": len(keys_chip),
            "n_chiptf_observed": len(obs_keys),
            "pearson_all_911": round(corr(xs_all, ys_all), 6),
            "pearson_observed_329": round(corr(xs_obs, ys_obs), 6),
            "frac_neg_all_snv": round(sum(x < 0 for x in xs_all) / len(xs_all), 4),
            "frac_neg_all_del": round(sum(y < 0 for y in ys_all) / len(ys_all), 4),
            "frac_both_neg_obs": round(sum(x < 0 and y < 0 for x, y in zip(xs_obs, ys_obs)) / len(obs_keys), 4),
            "median_obs_snv": round(float(np.median(xs_obs)), 6),
            "median_obs_del": round(float(np.median(ys_obs)), 6),
            "n_obs_abs030_snv": sum(abs(x) >= 0.30 for x in xs_obs),
            "n_obs_abs030_del": sum(abs(y) >= 0.30 for y in ys_obs),
            "accessibility_observed_only": acc_obs,
            "top10_obs_by_joint_min_abs": [
                {
                    "tf": m_snv[k]["tf_symbol"],
                    "track": k[1],
                    "ref_sum": float(m_snv[k]["ref_sum"]),
                    "snv_log2": float(m_snv[k]["log2_1p_alt_minus_ref"]),
                    "del_log2": float(m_del[k]["log2_1p_alt_minus_ref"]),
                }
                for k in top_obs
            ],
        }

    manifest = {
        "model": "AlphaGenome 2 API ALL_FOLDS",
        "sdk_version": importlib.metadata.version("alphagenome"),
        "condition": CONDITION,
        "runner_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "contexts": contexts,
        "matched_bin_stats": stats,
    }
    (out / "summary.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("Matched 512-bp rescore complete. Max REF diffs:",
          stats["shift_+0"]["max_abs_ref_diff_chiptf"],
          stats["shift_+64"]["max_abs_ref_diff_chiptf"], flush=True)


if __name__ == "__main__":
    main()
