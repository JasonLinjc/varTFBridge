#!/usr/bin/env python3
"""Run lightweight AlphaGenome 2 API REF vs ALT sensitivity check on 5 core K562 variants."""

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
ASSAYS = ("ATAC", "DNASE", "CAGE", "RNA_SEQ", "CHIP_TF")

CASES = [
    {
        "rsid": "rs144204502",
        "chrom": "chr17",
        "pos": 78187152,
        "ref": "C",
        "alt": "T",
        "windows": {
            "raw_FOODIE_16bp": (78187143, 78187159, None, {"ATAC", "DNASE"}),
            "variant_501bp": (78186901, 78187402, None, {"ATAC", "DNASE", "CHIP_TF"}),
            "TK1_TSS_501bp": (78186801, 78187302, "-", {"CAGE", "RNA_SEQ"}),
            "AFMID_TSS_501bp": (78187111, 78187612, "+", {"CAGE", "RNA_SEQ"}),
        },
        "focal_tfs": {"E2F6", "E2F8", "TFDP1", "NFIX", "ZIC2"},
    },
    {
        "rsid": "rs10133795",
        "chrom": "chr14",
        "pos": 23280407,
        "ref": "A",
        "alt": "T",
        "windows": {
            "raw_FOODIE_34bp": (23280398, 23280432, None, {"ATAC", "DNASE"}),
            "variant_501bp": (23280156, 23280657, None, {"ATAC", "DNASE", "CHIP_TF"}),
            "HOMEZ_TSS_501bp": (23285881, 23286382, "-", {"CAGE", "RNA_SEQ"}),
            "RNF212B_TSS_501bp": (23237685, 23238186, "+", {"CAGE", "RNA_SEQ"}),
        },
        "focal_tfs": {"GATA1", "GATA2", "TAL1", "HMBOX1", "TRPS1", "ZNF652"},
    },
    {
        "rsid": "rs187500777",
        "chrom": "chr10",
        "pos": 69315762,
        "ref": "A",
        "alt": "G",
        "windows": {
            "raw_FOODIE_21bp": (69315755, 69315776, None, {"ATAC", "DNASE"}),
            "variant_501bp": (69315511, 69316012, None, {"ATAC", "DNASE", "CHIP_TF"}),
            "HK1_alt_TSS_501bp": (69315534, 69316035, "+", {"CAGE", "RNA_SEQ"}),
            "HK1_MANE_TSS_501bp": (69318596, 69319097, "+", {"CAGE", "RNA_SEQ"}),
        },
        "focal_tfs": {"JUN", "FOS", "FOSL1", "JUND", "JUNB", "MAFK", "BACH1", "ATF3"},
    },
    {
        "rsid": "rs563995",
        "chrom": "chr19",
        "pos": 43774629,
        "ref": "G",
        "alt": "A",
        "windows": {
            "raw_FOODIE_32bp": (43774609, 43774641, None, {"ATAC", "DNASE"}),
            "variant_501bp": (43774378, 43774879, None, {"ATAC", "DNASE", "CHIP_TF"}),
            "KCNN4_TSS_501bp": (43781006, 43781507, "-", {"CAGE", "RNA_SEQ"}),
            "LYPD5_TSS_501bp": (43820405, 43820906, None, {"CAGE", "RNA_SEQ"}),
        },
        "focal_tfs": {"MAZ", "CTCFL", "CTCF", "GATA1", "TAL1"},
    },
    {
        "rsid": "rs649540",
        "chrom": "chr19",
        "pos": 43774627,
        "ref": "T",
        "alt": "G",
        "windows": {
            "raw_FOODIE_32bp": (43774609, 43774641, None, {"ATAC", "DNASE"}),
            "variant_501bp": (43774376, 43774877, None, {"ATAC", "DNASE", "CHIP_TF"}),
            "KCNN4_TSS_501bp": (43781006, 43781507, "-", {"CAGE", "RNA_SEQ"}),
            "LYPD5_TSS_501bp": (43820405, 43820906, None, {"CAGE", "RNA_SEQ"}),
        },
        "focal_tfs": {"MAZ", "CTCFL", "CTCF", "GATA1", "TAL1"},
    },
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


def matches_focal_tf(meta: dict[str, str], focal_tfs: set[str]) -> str | None:
    tf_field = str(meta.get("transcription_factor", "") or "").strip()
    if tf_field and tf_field in focal_tfs:
        return tf_field
    name = str(meta.get("name", "") or "")
    tokens = set(re.split(r"[^A-Za-z0-9]+", name))
    hits = sorted(tokens & focal_tfs)
    return hits[0] if hits else None


def make_interval(chrom: str, pos: int, shift: int) -> genome.Interval:
    start = ((pos - 1) // 128) * 128 + 64 - LENGTH // 2 + shift
    return genome.Interval(chrom, start, start + LENGTH)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--key-file", type=Path, required=True)
    args = parser.parse_args()

    out = args.out
    raw_dir = out / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)

    api_key = args.key_file.read_text(encoding="utf-8").strip()
    client = dna_client.create(
        api_key,
        model_version=dna_client.ModelVersion.ALL_FOLDS,
        timeout=30,
    )

    supported = retry_call(client.supported_conditions)
    k562_rows = supported[supported["condition"] == CONDITION]
    if len(k562_rows) != 1 or k562_rows.iloc[0]["biosample_name"] != "K562":
        raise ValueError(f"Expected single K562 condition {CONDITION}, got {k562_rows}")
    k562_meta = k562_rows.iloc[0].to_dict()
    (out / "k562_condition.tsv").write_text(k562_rows.to_csv(sep="\t", index=False), encoding="utf-8")

    outputs = [dna_client.OutputType[a] for a in ASSAYS]
    contexts_log: list[dict[str, object]] = []

    # Repeat-interval deterministic check on rs144204502 shift=0
    rep_path = out / "reference_repeat.json"
    if not rep_path.exists():
        c0 = CASES[0]
        iv0 = make_interval(c0["chrom"], c0["pos"], 0)
        p1 = retry_call(client.predict_interval, iv0, requested_outputs=outputs, condition=CONDITION)
        p2 = retry_call(client.predict_interval, iv0, requested_outputs=outputs, condition=CONDITION)
        rep_summary: dict[str, object] = {}
        for assay in ASSAYS:
            t1 = getattr(p1, assay.lower())
            t2 = getattr(p2, assay.lower())
            assert t1 is not None and t2 is not None and t1.metadata.equals(t2.metadata)
            assert np.isfinite(t1.values).all() and np.isfinite(t2.values).all()
            rep_summary[assay] = {
                "n_tracks": int(t1.num_tracks),
                "resolution": int(t1.resolution),
                "max_abs_delta": float(np.max(np.abs(t1.values - t2.values))),
            }
        rep_path.write_text(json.dumps(rep_summary, indent=2) + "\n", encoding="utf-8")
        print("Saved reference_repeat.json:", rep_summary, flush=True)

    for case in CASES:
        rsid = case["rsid"]
        chrom = case["chrom"]
        pos = case["pos"]
        ref = case["ref"]
        alt = case["alt"]
        variant = genome.Variant(chrom, pos, ref, alt, name=rsid)

        for shift in SHIFTS:
            out_tsv = raw_dir / f"{rsid}_shift{shift:+d}.tsv"
            interval = make_interval(chrom, pos, shift)
            if out_tsv.exists():
                contexts_log.append({"rsid": rsid, "shift": shift, "start0": interval.start, "end0": interval.end, "status": "resumed_existing"})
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

                for win_name, (lo, hi, req_strand, allowed_assays) in case["windows"].items():
                    if assay not in allowed_assays:
                        continue
                    if res != 1 and win_name.startswith("raw_FOODIE"):
                        continue
                    u = (lo - left) // res
                    v = (hi - left + res - 1) // res
                    assert 0 <= u < v <= len(a.values)
                    ref_sums = np.sum(a.values[u:v], axis=0, dtype=np.float64)
                    alt_sums = np.sum(b.values[u:v], axis=0, dtype=np.float64)
                    assert np.isfinite(ref_sums).all() and np.isfinite(alt_sums).all()
                    assert (ref_sums >= 0).all() and (alt_sums >= 0).all()

                    for j, meta in enumerate(records):
                        tf_hit = ""
                        if assay == "CHIP_TF":
                            matched = matches_focal_tf(meta, case["focal_tfs"])
                            if matched is None:
                                continue
                            tf_hit = matched
                        strand_val = str(meta.get("strand", "."))
                        if req_strand is not None and strand_val not in (req_strand, "."):
                            continue
                        r_val = float(ref_sums[j])
                        a_val = float(alt_sums[j])
                        delta_log2 = math.log2(1.0 + a_val) - math.log2(1.0 + r_val)
                        ratio = (a_val / r_val) if r_val > 0.0 else None
                        pct = ((a_val / r_val - 1.0) * 100.0) if r_val > 0.0 else None
                        rows.append(
                            {
                                "model": "AlphaGenome_2_API",
                                "model_version": "ALL_FOLDS",
                                "sdk_version": importlib.metadata.version("alphagenome"),
                                "rsid": rsid,
                                "variant": f"{chrom}:{pos}:{ref}>{alt}",
                                "condition": CONDITION,
                                "biosample": "K562",
                                "assay": assay,
                                "focal_tf_match": tf_hit or "NA",
                                "track": meta.get("name", ""),
                                "strand": strand_val,
                                "imputation_mode": meta.get("imputation_mode", k562_meta.get(assay.lower(), "unknown")),
                                "shift": shift,
                                "window": win_name,
                                "req_start0": lo,
                                "req_end0": hi,
                                "scored_start0": left + u * res,
                                "scored_end0": left + v * res,
                                "resolution": res,
                                "ref_sum": r_val,
                                "alt_sum": a_val,
                                "log2_1p_alt_minus_ref": delta_log2,
                                "alt_over_ref": ratio if ratio is not None else "NA",
                                "alt_pct_vs_ref": pct if pct is not None else "NA",
                            }
                        )

            assert rows, f"No rows produced for {rsid} shift={shift}"
            with out_tsv.open("wt", encoding="utf-8", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            contexts_log.append({"rsid": rsid, "shift": shift, "start0": interval.start, "end0": interval.end, "rows": len(rows), "status": "completed"})
            print(f"{rsid} shift={shift:+d}: {len(rows)} rows", flush=True)

    manifest = {
        "model": "AlphaGenome 2 API ALL_FOLDS",
        "sdk_version": importlib.metadata.version("alphagenome"),
        "condition": CONDITION,
        "biosample": "K562",
        "context_bp": LENGTH,
        "shifts": list(SHIFTS),
        "assays": list(ASSAYS),
        "checkpoint_hash": "not exposed by remote server",
        "reverse_complement_tested": False,
        "runner_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "contexts": contexts_log,
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("Completed all 5 variants across 3 shifts cleanly.", flush=True)


if __name__ == "__main__":
    main()
