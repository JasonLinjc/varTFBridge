#!/usr/bin/env python3
"""Extract selected rsIDs and traits from full munged blood GWAS files."""

import argparse
import gzip
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rsids", required=True, type=Path)
    parser.add_argument("--traits", required=True, type=Path)
    parser.add_argument("--sumstats-dir", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    return parser.parse_args()


def main():
    args = parse_args()
    rsids = {line.strip() for line in args.rsids.open() if line.strip()}
    traits = [line.strip() for line in args.traits.open() if line.strip()]
    found = set()
    with gzip.open(args.output, "wt") as output:
        output.write("trait\tSNP\tA1\tA2\tZ\tN\n")
        for trait in traits:
            path = args.sumstats_dir / (
                f"{trait}_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz"
            )
            if not path.exists():
                raise FileNotFoundError(path)
            count = 0
            with gzip.open(path, "rt") as handle:
                header = handle.readline().rstrip("\n").split("\t")
                index = {column: position for position, column in enumerate(header)}
                for line in handle:
                    fields = line.rstrip("\n").split("\t")
                    snp = fields[index["SNP"]]
                    if snp not in rsids:
                        continue
                    output.write(
                        "\t".join(
                            [
                                trait,
                                snp,
                                fields[index["A1"]],
                                fields[index["A2"]],
                                fields[index["Z"]],
                                fields[index["N"]],
                            ]
                        )
                        + "\n"
                    )
                    found.add(snp)
                    count += 1
            print(f"{trait}: {count:,} rows")
    print(f"Unique requested rsIDs found in at least one GWAS: {len(found):,}/{len(rsids):,}")


if __name__ == "__main__":
    main()
