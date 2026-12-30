#!/usr/bin/env python3
"""Validate significant-SNV bulk AVI shards and export allele-aware trait joins."""

import argparse
import gzip
import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path

import polars as pl


KEYS = ["chrom", "pos", "ref", "alt"]


def identity(path):
    path = Path(path).resolve()
    stat = path.stat()
    return {"path": str(path), "bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns,
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def write_json(path, value):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    tmp.replace(path)


def write_parquet(path, frame):
    tmp = path.with_name(path.name + ".tmp")
    frame.write_parquet(tmp, compression="zstd")
    tmp.replace(path)


def write_tsv(path, frame):
    tmp = path.with_name(path.name + ".tmp")
    with gzip.GzipFile(filename=str(tmp), mode="wb", compresslevel=5, mtime=0) as out:
        out.write(frame.write_csv(separator="\t", null_value="NA").encode())
    tmp.replace(path)


def check_tsv(path, expected):
    columns = KEYS + ["avi_raw", "avi_phred", "avi_status"]
    schema = {name: expected.schema[name] for name in columns}
    actual = pl.read_csv(path, separator="\t", columns=columns,
                         schema_overrides=schema, null_values="NA")
    if not actual.equals(expected.select(columns)):
        raise ValueError("TSV export changed keys, scores, or row order")


def checked_join(source, scores):
    result = source.join(scores, on=KEYS, how="left", validate="m:1", maintain_order="left")
    if result.height != source.height or not result.select(source.columns).equals(source):
        raise ValueError("Join changed source rows or existing annotations")
    if result["avi_status"].null_count():
        raise ValueError("A source key has no bulk lookup status")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--priority-results", required=True)
    p.add_argument("--shards", required=True)
    p.add_argument("--manifest", required=True)
    p.add_argument("--submission", required=True)
    p.add_argument("--output", required=True)
    args = p.parse_args()
    source = Path(args.priority_results)
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    status = json.loads((source / "status.json").read_text())
    manifest = json.loads(Path(args.manifest).read_text())
    submission = json.loads(Path(args.submission).read_text())
    original = pl.read_parquet(source / "variant_annotations.parquet")
    expected = original.select(KEYS).sort(KEYS)
    if expected.height != manifest["unique_snvs"] or expected.unique(KEYS).height != expected.height:
        raise ValueError("Significant variant input count or uniqueness differs")
    if identity(source / "variant_annotations.parquet")["sha256"] != manifest["source_sha256"]:
        raise ValueError("Significant input changed after staging")
    shard_files = []
    frames = []
    chromosome_counts = []
    for chrom in range(1, 23):
        folder = Path(args.shards) / f"chr{chrom}"
        path = folder / f"atlas_avi_chr{chrom}.parquet"
        metadata_path = path.with_suffix(".json")
        config_path = folder / "config.json"
        config = json.loads(config_path.read_text())
        metadata = json.loads(metadata_path.read_text())
        resource = submission["source"]
        if any(config["resource"][key] != resource[key] for key in ["path", "bytes", "mtime_ns"]):
            raise ValueError("Bulk resource identity differs")
        if config["kind"] != "avi" or config["columns"] != ["chrom", "pos", "ref", "alt", "raw_score", "phred"]:
            raise ValueError("Unexpected bulk extraction schema")
        payload_script = next(f for f in manifest["files"] if f["relative_path"] == "scripts/annotate_regenie_gpn_atlas.py")
        if config["script_sha256"] != payload_script["sha256"]:
            raise ValueError("Extraction script hash differs")
        frame = pl.read_parquet(path)
        wanted = expected.filter(pl.col("chrom") == str(chrom))
        if not frame.select(KEYS).sort(KEYS).equals(wanted):
            raise ValueError(f"chr{chrom}: allele key coverage differs")
        if frame.unique(KEYS).height != frame.height or metadata["rows"] != frame.height:
            raise ValueError("Duplicate keys or incorrect shard metadata")
        if not set(frame["atlas_avi_status"].unique()) <= {"matched", "not_in_resource"}:
            raise ValueError("Unexpected lookup status")
        matched = frame.filter(pl.col("atlas_avi_status") == "matched")
        absent = frame.filter(pl.col("atlas_avi_status") == "not_in_resource")
        for column in ["atlas_avi_raw_score", "atlas_avi_phred"]:
            if matched[column].null_count() or not matched[column].is_finite().all():
                raise ValueError("Matched AVI values must be finite")
            if absent[column].null_count() != absent.height:
                raise ValueError("Absent scores must remain null")
        if (matched["atlas_avi_phred"] < 0).any() or metadata["matched"] != matched.height:
            raise ValueError("Invalid PHRED or matched count")
        chromosome_counts.append({"chrom": str(chrom), "variants": frame.height,
                                  "matched": matched.height, "not_in_resource": absent.height})
        frames.append(frame.select(KEYS + [
            pl.col("atlas_avi_raw_score").alias("avi_raw"),
            pl.col("atlas_avi_phred").alias("avi_phred"),
            pl.col("atlas_avi_status").alias("avi_status")]))
        shard_files.extend([path, metadata_path, config_path])
    scores = pl.concat(frames).sort(KEYS)
    joined = checked_join(original, scores)
    output_files = []
    variant_path = output / "variant_annotations.parquet"
    write_parquet(variant_path, joined)
    output_files.append(variant_path)
    flat = joined.select(KEYS + ["max_log10p", "significant_association_rows",
                                 pl.col("significant_traits").list.join(";").alias("significant_traits"),
                                 "avi_raw", "avi_phred", "avi_status"])
    flat_path = output / "significant_variants_avi.tsv.gz"
    write_tsv(flat_path, flat)
    check_tsv(flat_path, flat)
    output_files.append(flat_path)
    trait_counts = []
    for trait, count in sorted(status["trait_association_rows"].items()):
        frame = pl.read_parquet(source / f"{trait}.parquet")
        if frame.height != count or not (frame["LOG10P"].cast(pl.Float64) >= -math.log10(5e-8)).all():
            raise ValueError("Trait input count or significance differs")
        result = checked_join(frame, scores)
        parquet = output / f"{trait}.parquet"
        write_parquet(parquet, result)
        output_files.append(parquet)
        # Nested API feature vectors remain intact in Parquet. TSV includes all
        # scalar source fields and scalar annotations, with trait lists flattened.
        nested = [name for name, dtype in result.schema.items() if dtype.is_nested()]
        tsv_frame = result.drop(nested).with_columns(
            result["significant_traits"].list.join(";").alias("significant_traits"))
        tsv = output / f"{trait}.tsv.gz"
        write_tsv(tsv, tsv_frame)
        check_tsv(tsv, result)
        output_files.append(tsv)
        if not pl.read_parquet(parquet).equals(result):
            raise ValueError("Exported Parquet differs after roundtrip")
        trait_counts.append({"trait": trait, "association_rows": result.height,
                             "unique_variants": result.select(KEYS).unique().height,
                             "matched_rows": result.filter(pl.col("avi_status") == "matched").height,
                             "missing_rows": result.filter(pl.col("avi_status") != "matched").height})
    if len(trait_counts) != 14 or sum(x["association_rows"] for x in trait_counts) != 1255101:
        raise ValueError("Full 14-trait significant association coverage differs")
    if not pl.read_parquet(variant_path).equals(joined):
        raise ValueError("Variant export roundtrip differs")
    summary = pl.DataFrame(trait_counts)
    summary.write_csv(output / "trait_mapping_summary.tsv", separator="\t")
    comparison = joined.filter(pl.col("avi_status") == "matched").select(
        (pl.col("avi_raw") - pl.col("atlas_avi_raw")).abs().max().alias("max_raw_abs_difference"),
        (pl.col("avi_phred") - pl.col("atlas_avi_phred_from_api_cdf")).abs().max().alias("max_phred_abs_difference"),
    ).to_dicts()[0]
    readme = (
        "# Significant erythroid variants mapped to published AVI\n\n"
        "Scope: 14 local erythroid REGENIE traits, MAF >= 0.01 and P <= 5e-8 in at least one trait; "
        "autosomal SNVs, exact GRCh38 chromosome/position/REF/ALT matching.\n\n"
        "`avi_raw` and `avi_phred` are the published bulk-table values. `avi_status` is `matched` "
        "or `not_in_resource`; missing values are null/NA, never zero-filled. "
        "Existing `atlas_avi_*` columns retain the API values and are not replaced. "
        "Bulk PHRED is distinct from PHRED calculated from API CDF, particularly in extreme tails.\n\n"
        "`significant_variants_avi.tsv.gz` is the compact unique-variant mapping. "
        "`variant_annotations.parquet` also preserves GPN and API annotations. "
        "Each trait has a Parquet file preserving all input fields and a compressed TSV with "
        "scalar columns; nested API feature vectors remain available in Parquet. "
        "`trait_mapping_summary.tsv` contains per-trait coverage.\n\n"
        "Source: `" + manifest["resource"] + "`. See `complete.json` for validation and provenance.\n"
    )
    (output / "README.md").write_text(readme)
    complete = {"completed_at": datetime.now(timezone.utc).isoformat(),
                "unique_variants": joined.height,
                "matched_variants": scores.filter(pl.col("avi_status") == "matched").height,
                "missing_variants": scores.filter(pl.col("avi_status") != "matched").height,
                "association_rows": sum(x["association_rows"] for x in trait_counts),
                "traits": trait_counts, "chromosomes": chromosome_counts,
                "api_comparison": comparison, "source": submission["source"],
                "input": identity(source / "variant_annotations.parquet"),
                "manifest": identity(args.manifest), "script": identity(__file__),
                "shards": [identity(p) for p in shard_files],
                "outputs": [identity(p) for p in output_files],
                "validation": "Exact input/allele-key coverage, all existing fields unchanged, finite matched values, explicit missingness, Parquet roundtrips and TSV key/score roundtrips checked."}
    write_json(output / "complete.json", complete)
    print(json.dumps({k: complete[k] for k in ["unique_variants", "matched_variants", "missing_variants", "association_rows", "api_comparison"]}), flush=True)


if __name__ == "__main__":
    main()
