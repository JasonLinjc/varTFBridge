#!/usr/bin/env python3
"""Prepare a frozen HPC-only AlphaGenome run for resolved missing GWFM variants."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import time

import numpy as np
import polars as pl


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def save(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--variants", type=Path, required=True)
    p.add_argument("--unresolved", type=Path, required=True)
    p.add_argument("--pilot-root", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--shards", type=int, default=32)
    p.add_argument("--run-label", default="ery14_gwfm_missing")
    p.add_argument("--expected-variants", type=int)
    p.add_argument("--resolver", type=Path)
    p.add_argument("--selection", default=(
        "latest hg38 GWFM PIP > 0.1 variants absent from prior local AlphaGenome scores"))
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    frame = pl.read_parquet(args.variants).sort("chrom", "pos", "ref", "alt")
    if args.expected_variants is not None:
        assert frame.height == args.expected_variants
    assert frame.select("chrom", "pos", "ref", "alt").unique().height == frame.height
    arrays = {
        "chrom": frame["chrom"].cast(pl.String).to_numpy().astype("U2"),
        "pos": frame["pos"].to_numpy(),
        "ref": frame["ref"].to_numpy().astype("U40"),
        "alt": frame["alt"].to_numpy().astype("U40"),
    }
    with (args.output / "variants.npz").open("wb") as f:
        np.savez_compressed(f, **arrays)
    metadata_columns = [
        "chrom", "pos", "ref", "alt", "variant_key", "traits", "max_pip",
        "ref_alt_source", "gwfm_ids", "candidate_status", "candidate_direction",
        "ensembl_primary", "opentargets_variant_id",
    ]
    frame.select([column for column in metadata_columns if column in frame.columns]).write_parquet(
        args.output / "variant_metadata.parquet")
    unresolved_name = args.unresolved.name
    shutil.copy2(args.unresolved, args.output / unresolved_name)
    for name in ["tracks.json", "pilot_input.json", "pilot_plan.json", "pilot_reference.npz"]:
        source = args.pilot_root / name
        if not source.exists():
            fallback = {"pilot_input.json":"input.json", "pilot_plan.json":"plan.json"}.get(name)
            source = args.pilot_root / fallback if fallback else source
        shutil.copy2(source, args.output / name)
    repo = Path(__file__).resolve().parents[1]
    deployed = {
        "predict_significant_local.py": repo / "hpc/blood_regenie_gpn_atlas/predict_significant_local.py",
        "validate_local_alphagenome.py": repo / "hpc/blood_regenie_gpn_atlas/validate_local_alphagenome.py",
        "run_significant_local_hpc.sh": repo / "hpc/blood_regenie_gpn_atlas/run_significant_local_hpc.sh",
    }
    for name, source in deployed.items():
        shutil.copy2(source, args.output / name)
    files = [p.name for p in args.output.iterdir() if p.is_file()]
    old_plan = json.loads((args.output / "pilot_plan.json").read_text())
    manifest = {
        "run_label":args.run_label, "n_variants":frame.height,
        "n_unresolved":sum(1 for _ in args.unresolved.open()) - 1,
        "unresolved_file":unresolved_name,
        "n_shards":args.shards, "batch_size":128,
        "partition":"gpu31", "max_concurrent_gpus":4, "time_limit":"04:00:00",
        "selection":args.selection,
        "context_bp":1048576, "orientation":"forward",
        "context_rule":"containing 128bp bin center; N-pad beyond reference boundaries",
        "score":"log2(1+sum(ALT))-log2(1+sum(REF)); official fixed-length indel sequence construction",
        "scorers":old_plan["scorers"], "checkpoint_sha256":old_plan["checkpoint_sha256"],
        "model_source_sha256": {"model.py":"7bd0db90c8d9d973e1d98bf1ca9188c5d97fc0aba40ec1e494a5de63a23e2982","heads.py":"3f99a8ca17e8f45d4eba2a977bbca62fa1100e7c19c55345c2891f4a05f2ebed","config.py":"ccf9099f60f016f09ded0a1746cb56354d63c9bcafde7ebddf41892596c91c03"},
        "fasta":"/__vartfbridge__/models/epinformer/data/reference/hg38/hg38.fa",
        "checkpoint":"/__vartfbridge__/models/chorus/downloads/alphagenome_pt/model_all_folds.safetensors",
        "metadata":"/__vartfbridge__/models/chorus/chorus/oracles/alphagenome_source/alphagenome_tracks.json",
        "fai_sha256":"3b425de206296a5c8053023fa5ca61da43cfe78c1737c12e58c83367c7e83c21",
        "fasta_size":3273481150, "fasta_mtime_ns":1774783185000000000,
        "input_sha256":sha(args.variants),
        "resolver_sha256":sha(args.resolver or repo / "scripts/resolve_gwfm_missing_indels.py"),
        "files":{name:sha(args.output/name) for name in files}, "created_at":time.time(),
    }
    save(args.output / "manifest.json", manifest)
    print(json.dumps({"variants":frame.height,"unresolved":manifest["n_unresolved"],
                      "shards":args.shards}))


if __name__ == "__main__":
    main()
