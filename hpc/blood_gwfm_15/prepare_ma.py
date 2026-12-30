#!/usr/bin/env python3
"""Prepare the 15 archived-panel blood phenotypes from raw EUR_CELL_2020 GWAS."""

import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path

TRAITS = [
    ("hematocrit", "hct"), ("hemoglobin", "hgb"),
    ("high_light_scatter_reticulocyte_count", "hlr"),
    ("high_light_scatter_reticulocyte_percentage", "hlr_p"),
    ("immature_reticulocyte_fraction", "irf"),
    ("lymphocyte_count", "lymph"), ("lymphocyte_percentage", "lymph_p"),
    ("mean_corpuscular_hemoglobin", "mch"),
    ("mean_corpuscular_hemoglobin_concentration", "mchc"),
    ("mean_corpuscular_volume", "mcv"), ("mean_sphered_cell_volume", "mscv"),
    ("red_blood_cell_count", "rbc"), ("red_cell_distribution_width", "rdw_cv"),
    ("reticulocyte_count", "ret"), ("reticulocyte_percentage", "ret_p"),
]
REQUIRED = {"SNP", "CHR", "BP", "ALLELE1", "ALLELE0", "A1FREQ", "BETA", "SE", "P_BOLT_LMM", "INFO", "N"}


def exclude_reason(row):
    try:
        chrom, pos = int(row["CHR"]), int(row["BP"])
        freq, beta, se, p, info = [float(row[k]) for k in ("A1FREQ", "BETA", "SE", "P_BOLT_LMM", "INFO")]
    except (ValueError, KeyError):
        return "invalid_numeric"
    if not all(math.isfinite(x) for x in (freq, beta, se, p, info)) or se <= 0 or not 0 <= p <= 1:
        return "invalid_numeric"
    if not 1 <= chrom <= 22 or pos <= 0:
        return "invalid_position_or_non_autosome"
    if chrom == 6 and 28_477_797 <= pos <= 33_448_354:
        return "mhc_hg19"
    a1, a2 = row["ALLELE1"].upper(), row["ALLELE0"].upper()
    if a1 not in "ACGT" or a2 not in "ACGT" or len(a1) != 1 or len(a2) != 1 or a1 == a2:
        return "non_biallelic_snv"
    if {a1, a2} in ({"A", "T"}, {"C", "G"}):
        return "strand_ambiguous"
    if info <= 0.9:
        return "info_le_0.9"
    if not 0.01 < freq < 0.99:
        return "maf_le_0.01"
    return ""


def make_manifest(args):
    rows = []
    for i, (trait, short) in enumerate(TRAITS):
        path = args.source_root / f"{short}_EUR_CELL_2020_deMHC.hg19.BOLT.txt"
        with path.open() as handle:
            missing = REQUIRED - set(handle.readline().split())
        if missing:
            raise ValueError(f"{path}: missing {sorted(missing)}")
        rows.append(dict(task_id=i, trait=trait, source_file=str(path)))
    out = args.output_root / "run_metadata" / "traits_15.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=["task_id", "trait", "source_file"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Validated all 15 source files: {out}")


def prepare(args):
    with (args.output_root / "run_metadata" / "traits_15.tsv").open() as handle:
        row = next(r for r in csv.DictReader(handle, delimiter="\t") if int(r["task_id"]) == args.task_id)
    trait = row["trait"]
    output = args.output_root / "input_ma" / f"{trait}.gwas.ma"
    qc_path = args.output_root / "qc" / f"{trait}.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    qc_path.parent.mkdir(parents=True, exist_ok=True)
    if output.exists() or qc_path.exists():
        raise SystemExit(f"Existing preparation for {trait}; inspect before rerun")
    temporary = output.with_suffix(".ma.partial")
    counts, source_ns, seen, duplicated = Counter(), Counter(), set(), set()
    with Path(row["source_file"]).open() as handle, temporary.open("w") as out:
        reader = csv.DictReader(handle, delimiter="\t")
        if REQUIRED - set(reader.fieldnames or []):
            raise ValueError("Missing input columns")
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["SNP", "A1", "A2", "freq", "b", "se", "p", "N"])
        for record in reader:
            counts["source_rows"] += 1
            source_ns[record["N"]] += 1
            reason = exclude_reason(record)
            if reason:
                counts[reason] += 1
                continue
            snp = record["SNP"]
            if snp in seen:
                duplicated.add(snp)
                counts["duplicate_additional_rows"] += 1
                continue
            seen.add(snp)
            writer.writerow([snp, record["ALLELE1"].upper(), record["ALLELE0"].upper(),
                             record["A1FREQ"], record["BETA"], record["SE"], record["P_BOLT_LMM"], args.analysis_n])
            counts["retained"] += 1
    if duplicated:
        filtered = output.with_suffix(".ma.filtered.partial")
        with temporary.open() as handle, filtered.open("w") as out:
            out.write(handle.readline())
            for line in handle:
                if line.split("\t", 1)[0] not in duplicated:
                    out.write(line)
        filtered.replace(temporary)
        counts["retained"] -= len(duplicated)
    counts["duplicate_ids_excluded_entirely"] = len(duplicated)
    (qc_path.parent / f"{trait}.duplicate_ids.txt").write_text("".join(s+"\n" for s in sorted(duplicated)))
    if counts["retained"] < args.min_rows:
        raise ValueError(f"Too few retained SNPs: {counts['retained']}")
    temporary.replace(output)
    qc_path.write_text(json.dumps(dict(trait=trait, source=row["source_file"], source_n_counts=dict(source_ns),
        analysis_n=args.analysis_n, counts=dict(counts), beta_scale="original_GWAS_scale_not_verified",
        coordinate_matching="rsID; GCTB eigen reference has hg38 coordinates"), indent=2)+"\n")
    print(f"{trait}: {dict(counts)}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["manifest", "prepare"])
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--source-root", type=Path, default=Path("/__vartfbridge__/shared/GWAS_summary_download/ZJX/deMHC"))
    parser.add_argument("--task-id", type=int)
    parser.add_argument("--analysis-n", type=int, default=408112)
    parser.add_argument("--min-rows", type=int, default=1_000_000)
    args = parser.parse_args()
    if args.stage == "manifest":
        make_manifest(args)
    else:
        prepare(args)


if __name__ == "__main__":
    main()
