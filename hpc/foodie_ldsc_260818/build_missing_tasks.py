#!/usr/bin/env python3
"""Build a resumable task table for missing FOODIE S-LDSC regressions."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


DEFAULT_TRAITS = (
    "rbc",
    "hgb",
    "hct",
    "mcv",
    "mch",
    "mchc",
    "rdw_cv",
    "mrv",
    "ret",
    "plt",
    "mpv",
    "lym",
    "mono",
    "neut",
    "eo",
    "baso",
    "irf",
    "hlr",
    "mscv",
    "pdw",
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--annotations", default="FPraw,NDRraw")
    parser.add_argument("--exclude-cell", action="append", default=[])
    parser.add_argument("--traits", default=",".join(DEFAULT_TRAITS))
    args = parser.parse_args()

    annotations = {
        value.strip() for value in args.annotations.split(",") if value.strip()
    }
    traits = [value.strip() for value in args.traits.split(",") if value.strip()]
    excluded_cells = set(args.exclude_cell)

    with args.manifest.open(encoding="utf-8", newline="") as handle:
        annotations_meta = [
            row
            for row in csv.DictReader(handle, delimiter="\t")
            if row["annotation"] in annotations and row["cell"] not in excluded_cells
        ]

    tasks: list[dict[str, str | int]] = []
    complete = 0
    for metadata in annotations_meta:
        stem = metadata["stem"]
        for trait in traits:
            expected = (
                args.results_dir
                / f"{trait}_baseline_plus_{stem}_ldsc.results"
            )
            if expected.is_file() and expected.stat().st_size > 0:
                complete += 1
                continue
            tasks.append(
                {
                    "task_id": len(tasks),
                    "cell": metadata["cell"],
                    "annotation": metadata["annotation"],
                    "stem": stem,
                    "trait": trait,
                    "expected_result": str(expected),
                }
            )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    columns = (
        "task_id",
        "cell",
        "annotation",
        "stem",
        "trait",
        "expected_result",
    )
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(tasks)

    total = len(annotations_meta) * len(traits)
    print(
        f"Selected {len(annotations_meta)} annotations and {len(traits)} traits: "
        f"{total} total pairs, {complete} complete, {len(tasks)} missing"
    )
    print(f"Task table: {args.output}")


if __name__ == "__main__":
    main()
