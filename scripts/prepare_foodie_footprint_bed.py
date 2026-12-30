#!/usr/bin/env python3
"""Convert a FOODIE footprint table to a headerless BED4 file.

The fourth BED column is a stable ``chrom:start-end`` identifier used by the
variant-to-TFBS workflow to recover the exact footprint sequence window.
"""

import argparse
import csv
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(
        description="Convert a FOODIE footprint table to headerless BED4."
    )
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    return parser.parse_args()


def main():
    args = parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)

    written = 0
    skipped = 0
    seen = set()
    with args.input.open(newline="") as input_handle, args.output.open(
        "w", newline=""
    ) as output_handle:
        reader = csv.DictReader(input_handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"Missing header in {args.input}")

        chrom_key = "Chrom" if "Chrom" in reader.fieldnames else "#chrom"
        required = {chrom_key, "Start", "End"}
        missing = required.difference(reader.fieldnames)
        if missing:
            raise ValueError(f"Missing required columns: {sorted(missing)}")

        writer = csv.writer(output_handle, delimiter="\t", lineterminator="\n")
        for row in reader:
            chrom = row[chrom_key]
            try:
                start = int(row["Start"])
                end = int(row["End"])
            except (TypeError, ValueError):
                skipped += 1
                continue
            if not chrom.startswith("chr") or start < 0 or end <= start:
                skipped += 1
                continue

            key = (chrom, start, end)
            if key in seen:
                continue
            seen.add(key)
            writer.writerow([chrom, start, end, f"{chrom}:{start}-{end}"])
            written += 1

    print(f"Wrote {written:,} unique footprints to {args.output}")
    print(f"Skipped {skipped:,} invalid rows")


if __name__ == "__main__":
    main()
