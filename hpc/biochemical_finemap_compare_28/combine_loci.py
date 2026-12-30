#!/usr/bin/env python3
"""Combine per-trait locus manifests and assign stable array-task IDs."""

import argparse
import csv
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--traits", required=True, type=Path)
    parser.add_argument("--output-root", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument(
        "--allow-missing",
        action="store_true",
        help="Permit a deliberately partial trait pilot",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    with args.traits.open() as handle:
        traits = list(csv.DictReader(handle, delimiter="\t"))
    rows = []
    for trait_row in traits:
        trait = trait_row["trait"]
        path = args.output_root / "trait_manifests" / f"{trait}.tsv"
        if not path.is_file():
            if args.allow_missing:
                continue
            raise SystemExit(f"Missing trait manifest: {path}")
        with path.open() as handle:
            rows.extend(csv.DictReader(handle, delimiter="\t"))
    rows.sort(key=lambda row: (row["trait"], int(row["chrom"]), int(row["start"])))
    if not rows:
        raise SystemExit("No loci found")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fields = ["task_id"] + list(rows[0])
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for task_id, row in enumerate(rows):
            writer.writerow({"task_id": task_id, **row})
    print(f"Wrote {len(rows)} loci to {args.output}")


if __name__ == "__main__":
    main()
