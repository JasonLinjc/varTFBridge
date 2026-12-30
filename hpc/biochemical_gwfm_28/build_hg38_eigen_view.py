#!/usr/bin/env python3
"""Create an hg38-coordinate view of the official GCTB 13M eigen LD panel.

LD values, SNP order, alleles, frequencies, indices, and block membership are
unchanged. Only the chromosome/physical-position metadata in snp.info are
replaced with uniquely lifted hg38 coordinates. Unmapped or cross-chromosome
records receive position 0 and are recorded in QC for downstream exclusion.
"""

import argparse
import csv
import gzip
import os
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-eigen", required=True, type=Path)
    parser.add_argument("--position-map", required=True, type=Path)
    parser.add_argument("--output-eigen", required=True, type=Path)
    parser.add_argument(
        "--annotation",
        type=Path,
        default=Path(
            "/__vartfbridge__/shared/databases/GCTB/hg19/"
            "annot_bolt_clean.txt"
        ),
    )
    parser.add_argument(
        "--gene-map",
        type=Path,
        default=Path(
            "/__vartfbridge__/shared/databases/GCTB/"
            "gene_map_hg38_hg19.txt"
        ),
    )
    args = parser.parse_args()

    source_snp = args.source_eigen / "snp.info"
    source_ldm = args.source_eigen / "ldm.info"
    if not source_snp.is_file() or not source_ldm.is_file():
        raise SystemExit(f"Incomplete source eigen directory: {args.source_eigen}")

    args.output_eigen.mkdir(parents=True, exist_ok=True)
    for source in sorted(args.source_eigen.glob("block*.eigen.bin")):
        destination = args.output_eigen / source.name
        if destination.exists() or destination.is_symlink():
            if destination.resolve() != source.resolve():
                raise SystemExit(f"Conflicting existing link: {destination}")
        else:
            destination.symlink_to(source.resolve())

    # GWFM credible-set construction also requires pairwise LD above the
    # configured r-squared threshold.  Official eigen bundles sometimes ship
    # this alongside the eigen blocks and sometimes require it to be generated
    # with ``gctb --get-pwld``.  Preserve a supplied file when present.
    for source in sorted(args.source_eigen.glob("*.pwld")):
        destination = args.output_eigen / source.name
        if destination.exists() or destination.is_symlink():
            if destination.resolve() != source.resolve():
                raise SystemExit(f"Conflicting existing link: {destination}")
        else:
            destination.symlink_to(source.resolve())

    ldm_destination = args.output_eigen / "ldm.info"
    if not ldm_destination.exists():
        ldm_destination.symlink_to(source_ldm.resolve())

    for source, filename in (
        (args.annotation, "annot_baseline2.2_13M.snpid.txt"),
        (args.gene_map, "gene_map_hg38_hg19.txt"),
    ):
        if not source.is_file():
            raise SystemExit(f"Missing reference file: {source}")
        destination = args.output_eigen / filename
        if destination.exists() or destination.is_symlink():
            if destination.resolve() != source.resolve():
                raise SystemExit(f"Conflicting existing link: {destination}")
        else:
            destination.symlink_to(source.resolve())

    output_snp = args.output_eigen / "snp.info"
    temporary_snp = output_snp.with_suffix(f".info.tmp.{os.getpid()}")
    qc_path = args.output_eigen / "hg38_coordinate_qc.tsv"
    counts = {"mapped": 0, "unmapped": 0, "cross_chrom": 0}

    with source_snp.open() as source_handle, gzip.open(
        args.position_map, "rt", newline=""
    ) as map_handle, temporary_snp.open("w") as output_handle:
        source_header = source_handle.readline().split()
        expected_header = [
            "Chrom",
            "ID",
            "Index",
            "GenPos",
            "PhysPos",
            "A1",
            "A2",
            "A1Freq",
            "N",
            "Block",
        ]
        if source_header != expected_header:
            raise SystemExit(f"Unexpected source header: {source_header}")
        output_handle.write("\t".join(expected_header) + "\n")

        map_reader = csv.DictReader(map_handle, delimiter="\t")
        map_iterator = iter(map_reader)
        source_rows = 0
        for source_rows, source_line in enumerate(source_handle, start=1):
            try:
                mapped = next(map_iterator)
            except StopIteration as error:
                raise SystemExit("Position map ended before snp.info") from error
            fields = source_line.split()
            if len(fields) != 10:
                raise SystemExit(f"Malformed snp.info row {source_rows + 1}")
            if fields[1] != mapped["ID"]:
                raise SystemExit(
                    f"SNP-order mismatch at row {source_rows + 1}: "
                    f"{fields[1]} != {mapped['ID']}"
                )

            status = mapped["status"]
            if status not in counts:
                raise SystemExit(f"Unexpected mapping status: {status}")
            counts[status] += 1
            if status == "mapped":
                fields[0] = mapped["Chrom_hg38"]
                fields[4] = mapped["PhysPos_hg38"]
            else:
                fields[4] = "0"
            output_handle.write("\t".join(fields) + "\n")

        if next(map_iterator, None) is not None:
            raise SystemExit("Position map has more rows than snp.info")

    expected_blocks = len(list(args.source_eigen.glob("block*.eigen.bin")))
    if source_rows != 13_065_104 or expected_blocks != 964:
        temporary_snp.unlink(missing_ok=True)
        raise SystemExit(
            f"Unexpected reference dimensions: {source_rows} SNPs, "
            f"{expected_blocks} blocks"
        )
    temporary_snp.replace(output_snp)

    with qc_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "count"])
        writer.writerow(["reference_snps", source_rows])
        writer.writerow(["eigen_blocks", expected_blocks])
        for key, value in counts.items():
            writer.writerow([key, value])

    print(f"Created hg38 eigen view: {args.output_eigen}")
    print(
        f"SNPs={source_rows}; mapped={counts['mapped']}; "
        f"unmapped={counts['unmapped']}; cross_chrom={counts['cross_chrom']}"
    )


if __name__ == "__main__":
    main()
