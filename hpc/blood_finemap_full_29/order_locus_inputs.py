#!/usr/bin/env python3
"""Match PLINK LD order and generate SuSiE/FINEMAP input files."""

import argparse
import csv
import statistics
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-summary", required=True, type=Path)
    parser.add_argument("--snplist", required=True, type=Path)
    parser.add_argument("--ld", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--min-variants", type=int, default=50)
    parser.add_argument("--max-variants", type=int, default=15_000)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with args.raw_summary.open() as handle:
        rows = {row["rsid"]: row for row in csv.DictReader(handle, delimiter="\t")}
    with args.snplist.open() as handle:
        variant_ids = [line.strip() for line in handle if line.strip()]
    if len(variant_ids) != len(set(variant_ids)):
        raise SystemExit(f"Duplicate IDs in {args.snplist}")
    missing = [variant_id for variant_id in variant_ids if variant_id not in rows]
    if missing:
        raise SystemExit(f"{len(missing)} LD variants are absent from the summary table")
    if not args.min_variants <= len(variant_ids) <= args.max_variants:
        raise SystemExit(
            f"Locus has {len(variant_ids)} variants; required range is "
            f"{args.min_variants}-{args.max_variants}"
        )
    ld_rows = sum(1 for line in args.ld.open() if line.strip())
    if ld_rows != len(variant_ids):
        raise SystemExit(
            f"LD row count {ld_rows} differs from SNP count {len(variant_ids)}"
        )

    ordered = [rows[variant_id] for variant_id in variant_ids]
    full_fields = list(ordered[0])
    summary_path = args.output_dir / "summary.tsv"
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=full_fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(ordered)

    finemap_dir = args.output_dir / "finemap"
    finemap_dir.mkdir(exist_ok=True)
    z_path = finemap_dir / "input.z"
    z_fields = ["rsid", "chromosome", "position", "allele1", "allele2", "maf", "beta", "se"]
    with z_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=z_fields, delimiter=" ", lineterminator="\n"
        )
        writer.writeheader()
        for row in ordered:
            writer.writerow({field: row[field] for field in z_fields})

    sample_size = round(statistics.median(float(row["n"]) for row in ordered))
    (args.output_dir / "n_samples.txt").write_text(f"{sample_size}\n")
    master_path = finemap_dir / "master"
    master_fields = ["z", "ld", "snp", "config", "cred", "log", "n_samples"]
    master_row = {
        "z": z_path.resolve(),
        "ld": args.ld.resolve(),
        "snp": (finemap_dir / "output.snp").resolve(),
        "config": (finemap_dir / "output.config").resolve(),
        "cred": (finemap_dir / "output.cred").resolve(),
        "log": (finemap_dir / "output.log").resolve(),
        "n_samples": sample_size,
    }
    with master_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=master_fields, delimiter=";", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerow(master_row)

    with (args.output_dir / "input_qc.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerow(["variants_raw", len(rows)])
        writer.writerow(["variants_in_ld", len(variant_ids)])
        writer.writerow(["median_gwas_n", sample_size])
        writer.writerow(["ld_rows", ld_rows])
    print(f"Ordered {len(variant_ids)} variants; median N={sample_size}")


if __name__ == "__main__":
    main()
