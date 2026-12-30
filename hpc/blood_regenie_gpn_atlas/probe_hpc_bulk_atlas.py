#!/usr/bin/env python3
"""Compare an indexed AVI release with saved API scores and time exact joins."""

import argparse
import json
import math
import time
from pathlib import Path

import polars as pl
import pysam


KEYS = ["chrom", "pos", "ref", "alt"]


def identity(path):
    path = Path(path).resolve()
    stat = path.stat()
    return {"path": str(path), "bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def lookup(tb, queries, window_bp=None):
    found = {}
    scanned = 0
    for chrom, query in queries.partition_by("chrom", as_dict=True).items():
        chrom = chrom[0]
        wanted = set(query.select(KEYS).iter_rows())
        positions = sorted(set(query["pos"].to_list()))
        intervals = (
            [(pos - 1, pos) for pos in positions]
            if window_bp is None
            else [(w * window_bp, (w + 1) * window_bp)
                  for w in sorted(set((pos - 1) // window_bp for pos in positions))]
        )
        for lo, hi in intervals:
            for line in tb.fetch("chr" + chrom, lo, hi):
                scanned += 1
                fields = line.split("\t")
                if len(fields) != 6:
                    raise ValueError("Unexpected bulk schema")
                key = (fields[0].removeprefix("chr"), int(fields[1]), fields[2], fields[3])
                if key not in wanted:
                    continue
                if key in found:
                    raise ValueError("Duplicate allele key in bulk source")
                value = (float(fields[4]), float(fields[5]))
                if not all(math.isfinite(x) for x in value):
                    raise ValueError("Nonfinite bulk score")
                found[key] = value
    return found, scanned


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--resource", required=True)
    p.add_argument("--api-sample", required=True)
    p.add_argument("--variants", required=True)
    p.add_argument("--output", required=True)
    args = p.parse_args()
    resource = identity(args.resource)
    index = identity(args.resource + ".tbi")
    samples = pl.DataFrame(json.loads(Path(args.api_sample).read_text()))
    with pysam.TabixFile(args.resource) as tb:
        if tb.header != ["#CHROM\tPOS\tREF\tALT\traw_score\tPHRED"]:
            raise ValueError("Bulk header differs from expected AVI release")
        started = time.monotonic()
        found, scanned = lookup(tb, samples)
        differences = []
        missing = []
        for row in samples.iter_rows(named=True):
            key = tuple(row[k] for k in KEYS)
            if key not in found:
                missing.append(key)
                continue
            raw, phred = found[key]
            differences.append({
                "key": key,
                "raw_abs_difference": abs(raw - row["atlas_avi_raw"]),
                "published_phred": phred,
                "api_cdf_derived_phred": row["atlas_avi_phred_from_api_cdf"],
                "phred_abs_difference": abs(phred - row["atlas_avi_phred_from_api_cdf"]),
                "cdf_difference_from_rounded_phred": abs(1 - 10 ** (-phred / 10) - row["atlas_avi_cdf"]),
            })
        comparison = {
            "requested": samples.height,
            "matched": len(found),
            "missing_keys": missing,
            "elapsed_seconds": time.monotonic() - started,
            "raw_max_abs_difference": max(x["raw_abs_difference"] for x in differences),
            "raw_within_5_decimal_rounding": all(x["raw_abs_difference"] <= 5.1e-6 for x in differences),
            "cdf_max_difference_from_rounded_phred": max(x["cdf_difference_from_rounded_phred"] for x in differences),
            "largest_phred_differences": sorted(differences, key=lambda x: x["phred_abs_difference"], reverse=True)[:10],
        }
        print(json.dumps({"comparison": comparison}), flush=True)
        union = pl.read_parquet(args.variants).select(KEYS)
        benchmarks = []
        for chrom, lo in [("1", 55000000), ("12", 50000000), ("22", 25000000)]:
            query = union.filter((pl.col("chrom") == chrom) & pl.col("pos").is_between(lo + 1, lo + 200000))
            reference = None
            for window_bp in [None, 1000, 10000]:
                started = time.monotonic()
                result, scanned = lookup(tb, query, window_bp)
                elapsed = time.monotonic() - started
                if reference is None:
                    reference = result
                elif result != reference:
                    raise ValueError("Lookup methods disagree")
                benchmark = {"chrom": chrom, "start_0based": lo, "span_bp": 200000,
                             "window_bp": window_bp, "requested": query.height,
                             "matched": len(result), "rows_scanned": scanned,
                             "elapsed_seconds": elapsed,
                             "requested_variants_per_second": query.height / elapsed}
                benchmarks.append(benchmark)
                print(json.dumps({"benchmark": benchmark}), flush=True)
    if identity(args.resource) != resource or identity(args.resource + ".tbi") != index:
        raise ValueError("Bulk resource changed during probe")
    result = {"source": resource, "index": index, "api_sample": identity(args.api_sample),
              "variants": identity(args.variants), "comparison": comparison, "benchmarks": benchmarks,
              "note": "Published PHRED is retained as published; it is not substituted for the API CDF."}
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_suffix(".tmp")
    temporary.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    temporary.replace(output)


if __name__ == "__main__":
    main()
