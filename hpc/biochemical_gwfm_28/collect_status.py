#!/usr/bin/env python3
"""Collect checkpoint and key output counts for the 28-trait GWFM run."""

import argparse
import csv
from pathlib import Path


def count_data_rows(path: Path) -> int:
    if not path.is_file():
        return 0
    with path.open("rb") as handle:
        return max(sum(1 for _ in handle) - 1, 0)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--traits", required=True, type=Path)
    parser.add_argument("--output-root", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    with args.traits.open(newline="") as handle:
        traits = list(csv.DictReader(handle, delimiter="\t"))

    rows = []
    for record in traits:
        trait = record["trait"]
        prefix = args.output_root / "results" / trait
        rows.append(
            {
                "task_id": record["task_id"],
                "trait": trait,
                "prepared": int((args.output_root / "input_ma" / f"{trait}.gwas.ma").is_file()),
                "imputed": int((args.output_root / "imputed" / f"{trait}.imputed.ma").is_file()),
                "complete": int((args.output_root / "status" / f"{trait}.complete").is_file()),
                "snpRes_rows": count_data_rows(Path(f"{prefix}.snpRes")),
                "lcs_rows": count_data_rows(Path(f"{prefix}.lcs")),
                "gcs_rows": count_data_rows(Path(f"{prefix}.gcs")),
            }
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    complete = sum(row["complete"] for row in rows)
    print(f"Collected {len(rows)} traits; {complete} complete: {args.output}")


if __name__ == "__main__":
    main()
