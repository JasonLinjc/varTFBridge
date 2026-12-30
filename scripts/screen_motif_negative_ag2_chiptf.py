#!/usr/bin/env python3
"""Run unbiased 911-track AlphaGenome 2 K562 CHIP_TF + accessibility screen on 8 motif-negative prioritized variants."""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata
import json
import math
import os
import re
import time
from pathlib import Path

# Mirror uppercase proxy env vars to lowercase / grpc_proxy for gRPC C-core before client creation.
if "HTTPS_PROXY" in os.environ and "https_proxy" not in os.environ:
    os.environ["https_proxy"] = os.environ["HTTPS_PROXY"]
    os.environ.setdefault("http_proxy", os.environ.get("HTTP_PROXY", os.environ["HTTPS_PROXY"]))
    os.environ.setdefault("grpc_proxy", os.environ["HTTPS_PROXY"])

import grpc
import numpy as np
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client

LENGTH = 1_048_576
SHIFTS = (0, -128, 128)
CONDITION = "EFO:0002067"
ASSAYS = ("ATAC", "DNASE", "CHIP_TF")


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
    # Example format: EFO:0002067_TF ChIP-seq-encode-E2F6-single-ended
    m = re.search(r"ChIP-seq-[^-]+-([A-Za-z0-9_.\-]+?)-(?:paired|single)-ended", name)
    if m:
        return m.group(1)
    return name


def load_targets(s2_path: Path) -> list[dict[str, object]]:
    targets: list[dict[str, object]] = []
    with s2_path.open("rt", encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["usable_TFs"] not in ("NA", ""):
                continue
            if r["AG_accessibility_interpretation"] not in (
                "both_context_stable_loss",
                "both_context_stable_gain",
            ):
                continue
            # variant_hg38 format: chr14:73741638:C>A
            chrom, pos_s, alleles = r["variant_hg38"].split(":")
            ref, alt = alleles.split(">")
            pos = int(pos_s)
            fp_start0 = int(r["fp_start0"])
            fp_end0 = int(r["fp_end0"])
            safe_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", r["rsid"])
            targets.append(
                {
                    "rsid": r["rsid"],
                    "safe_id": safe_id,
                    "variant_key": r["variant_key"],
                    "variant_hg38": r["variant_hg38"],
                    "tier": r["genetic_priority_tier_v2"],
                    "trait": r["trait"],
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "is_indel": len(ref) != 1 or len(alt) != 1,
                    "fp_id": r["fp_id"],
                    "fp_start0": fp_start0,
                    "fp_end0": fp_end0,
                    "ag1_dnase": r["AG_DNASE_primary"],
                    "ag1_atac": r["AG_ATAC_primary"],
                    "ag1_interp": r["AG_accessibility_interpretation"],
                    "expressed_genes": r["expressed_target_genes"],
                }
            )
    return targets


def make_interval(chrom: str, pos: int, shift: int) -> genome.Interval:
    start = ((pos - 1) // 128) * 128 + 64 - LENGTH // 2 + shift
    return genome.Interval(chrom, start, start + LENGTH)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--s2",
        type=Path,
        default=Path("manuscript/foodie_integrative_analysis_20261123/supplementary_tables/Supplementary_Table_S2_K562_44_prioritized.tsv"),
    )
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--key-file", type=Path, required=True)
    parser.add_argument("--timeout", type=float, default=120.0)
    args = parser.parse_args()

    out = args.out
    raw_dir = out / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)

    targets = load_targets(args.s2)
    assert len(targets) == 8, f"Expected 8 motif-negative AG-stable S2 variants, got {len(targets)}"
    (out / "targets.json").write_text(json.dumps(targets, indent=2) + "\n", encoding="utf-8")

    api_key = args.key_file.read_text(encoding="utf-8").strip()
    client = dna_client.create(
        api_key,
        model_version=dna_client.ModelVersion.ALL_FOLDS,
        timeout=args.timeout,
    )

    supported = retry_call(client.supported_conditions)
    k562_rows = supported[supported["condition"] == CONDITION]
    if len(k562_rows) != 1 or k562_rows.iloc[0]["biosample_name"] != "K562":
        raise ValueError(f"Expected single K562 condition {CONDITION}")
    k562_meta = k562_rows.iloc[0].to_dict()

    outputs = [dna_client.OutputType[a] for a in ASSAYS]

    # Deterministic repeat check on first target shift=0
    rep_path = out / "reference_repeat.json"
    if not rep_path.exists():
        t0 = targets[0]
        iv0 = make_interval(str(t0["chrom"]), int(t0["pos"]), 0)
        p1 = retry_call(client.predict_interval, iv0, requested_outputs=outputs, condition=CONDITION)
        p2 = retry_call(client.predict_interval, iv0, requested_outputs=outputs, condition=CONDITION)
        rep_summary: dict[str, object] = {}
        for assay in ASSAYS:
            a1 = getattr(p1, assay.lower())
            a2 = getattr(p2, assay.lower())
            assert a1 is not None and a2 is not None and a1.metadata.equals(a2.metadata)
            assert np.isfinite(a1.values).all() and np.isfinite(a2.values).all()
            rep_summary[assay] = {
                "n_tracks": int(a1.num_tracks),
                "resolution": int(a1.resolution),
                "max_abs_delta": float(np.max(np.abs(a1.values - a2.values))),
            }
        rep_path.write_text(json.dumps(rep_summary, indent=2) + "\n", encoding="utf-8")
        print("Saved reference_repeat.json:", rep_summary, flush=True)

    contexts_log: list[dict[str, object]] = []
    sdk_ver = importlib.metadata.version("alphagenome")

    for t in targets:
        rsid = str(t["rsid"])
        safe_id = str(t["safe_id"])
        chrom = str(t["chrom"])
        pos = int(t["pos"])
        ref = str(t["ref"])
        alt = str(t["alt"])
        fp_start0 = int(t["fp_start0"])
        fp_end0 = int(t["fp_end0"])
        is_indel = bool(t["is_indel"])
        variant = genome.Variant(chrom, pos, ref, alt, name=rsid)

        windows = {
            "raw_FOODIE": (fp_start0, fp_end0, {"ATAC", "DNASE"}),
            "variant_501bp": (pos - 251, pos + 250, {"ATAC", "DNASE", "CHIP_TF"}),
        }

        for shift in SHIFTS:
            out_tsv = raw_dir / f"{safe_id}_shift{shift:+d}.tsv"
            interval = make_interval(chrom, pos, shift)
            if out_tsv.exists():
                contexts_log.append(
                    {"rsid": rsid, "shift": shift, "start0": interval.start, "end0": interval.end, "status": "resumed_existing"}
                )
                continue

            pred = retry_call(
                client.predict_variant,
                interval,
                variant,
                requested_outputs=outputs,
                condition=CONDITION,
            )
            rows: list[dict[str, object]] = []
            for assay in ASSAYS:
                a = getattr(pred.reference, assay.lower())
                b = getattr(pred.alternate, assay.lower())
                if a is None or b is None or a.num_tracks == 0:
                    continue
                assert a.metadata.equals(b.metadata) and a.values.shape == b.values.shape
                assert a.interval.chromosome == chrom and a.interval.start == b.interval.start
                res = int(a.resolution)
                left = int(a.interval.start)
                records = a.metadata.to_dict("records")

                for win_name, (lo, hi, allowed_assays) in windows.items():
                    if assay not in allowed_assays:
                        continue
                    if res != 1 and win_name == "raw_FOODIE":
                        continue
                    u = (lo - left) // res
                    v = (hi - left + res - 1) // res
                    assert 0 <= u < v <= len(a.values)
                    ref_sums = np.sum(a.values[u:v], axis=0, dtype=np.float64)
                    alt_sums = np.sum(b.values[u:v], axis=0, dtype=np.float64)
                    assert np.isfinite(ref_sums).all() and np.isfinite(alt_sums).all()
                    assert (ref_sums >= 0).all() and (alt_sums >= 0).all()

                    for j, meta in enumerate(records):
                        tf_sym = parse_tf_symbol(meta) if assay == "CHIP_TF" else "NA"
                        r_val = float(ref_sums[j])
                        a_val = float(alt_sums[j])
                        delta_log2 = math.log2(1.0 + a_val) - math.log2(1.0 + r_val)
                        pct = ((a_val / r_val - 1.0) * 100.0) if r_val > 0.0 else None
                        rows.append(
                            {
                                "rsid": rsid,
                                "variant_hg38": t["variant_hg38"],
                                "is_indel": str(is_indel),
                                "assay": assay,
                                "tf_symbol": tf_sym,
                                "track": str(meta.get("name", "")),
                                "imputation_mode": str(meta.get("imputation_mode", k562_meta.get(assay.lower(), "unknown"))),
                                "shift": shift,
                                "window": win_name,
                                "resolution": res,
                                "ref_sum": f"{r_val:.6f}",
                                "alt_sum": f"{a_val:.6f}",
                                "log2_1p_alt_minus_ref": f"{delta_log2:+.6f}",
                                "alt_pct_vs_ref": f"{pct:+.4f}" if pct is not None else "NA",
                            }
                        )

            assert rows, f"No rows for {rsid} shift={shift}"
            with out_tsv.open("wt", encoding="utf-8", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            contexts_log.append(
                {
                    "rsid": rsid,
                    "shift": shift,
                    "start0": interval.start,
                    "end0": interval.end,
                    "rows": len(rows),
                    "status": "completed",
                }
            )
            print(f"{rsid} shift={shift:+d}: {len(rows)} rows", flush=True)

    manifest = {
        "model": "AlphaGenome 2 API ALL_FOLDS",
        "sdk_version": sdk_ver,
        "condition": CONDITION,
        "biosample": "K562",
        "context_bp": LENGTH,
        "shifts": list(SHIFTS),
        "assays": list(ASSAYS),
        "n_targets": len(targets),
        "checkpoint_hash": "not exposed by remote server",
        "reverse_complement_tested": False,
        "runner_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "contexts": contexts_log,
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("Completed all 8 motif-negative variants across 3 shifts cleanly.", flush=True)


if __name__ == "__main__":
    main()
