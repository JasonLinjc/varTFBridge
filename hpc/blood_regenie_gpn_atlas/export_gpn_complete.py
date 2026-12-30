#!/usr/bin/env python3
"""Combine validated GPN-Star P/M/V annotations for the full common-SNV union."""

import argparse
import importlib.util
import json
from pathlib import Path

import polars as pl

REPO = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("base", Path(__file__).with_name("run_erythroid14.py"))
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)


def export(root):
    validation_path = REPO / "reports/erythroid14_gpn_atlas_20260912/gpn_completion_validation.json"
    validation = json.loads(validation_path.read_text())
    if not validation.get("all_66_files_validated"):
        raise ValueError("Full GPN validation is required before export")
    files = sorted((root / "gpn").glob("chr*/*/gpn_*_chr*.parquet"))
    if len(files) != 66:
        raise ValueError("Expected 22 chromosomes for each of three GPN models")
    out = base.annotation.checkpoint(root / "gpn_complete", {
        "validation": base.annotation.identity(validation_path),
        "source_files": [base.annotation.identity(p) for p in files],
        "union": base.annotation.identity(root / "variants/union.parquet"),
        "export_script_sha256": base.sha256(__file__),
    })
    if (out / "complete.json").exists():
        return
    parts = []
    for chrom in range(1, 23):
        frame = pl.read_parquet(root / "variants" / f"chr{chrom}.parquet")
        for model in ("P", "M", "V"):
            scores = pl.read_parquet(root / "gpn" / f"chr{chrom}" / model / f"gpn_{model}_chr{chrom}.parquet")
            frame = frame.join(scores, on=base.KEYS, how="left", validate="1:1")
            if frame[f"gpn_{model}_status"].null_count():
                raise ValueError("GPN join lost a requested allele key")
        parts.append(frame)
    combined = pl.concat(parts)
    if combined.height != validation["all_common_snvs"]:
        raise ValueError("Combined GPN table has an unexpected row count")
    target = out / "variant_annotations.parquet"
    base.annotation.save_parquet(combined, target)
    if pl.scan_parquet(target).select(pl.len()).collect().item() != combined.height:
        raise ValueError("Saved GPN table has an unexpected row count")
    base.annotation.write_json(out / "complete.json", {
        "unique_common_snvs": combined.height, "columns": combined.columns,
        "revision": validation["revision"], "models": validation["models"],
        "note": "GPN-Star only. Exact hg38 chrom,pos,ref,alt keys; absent resource scores remain null and not_in_resource. Atlas full-union retrieval continues independently.",
    })
    print(json.dumps({"path": str(target), "rows": combined.height, "bytes": target.stat().st_size}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default=str(REPO / "results/erythroid14_gpn_atlas_20260912_full"))
    export(Path(parser.parse_args().output).resolve())
