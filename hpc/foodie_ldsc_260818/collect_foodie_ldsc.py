#!/usr/bin/env python3
"""Collect custom-annotation rows from FOODIE LDSC result files."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


RESULT_RE = re.compile(
    r"^(?P<trait>.+)_baseline_plus_(?P<annotation>.+)_ldsc\.results$"
)
METRICS = (
    "Prop._SNPs",
    "Prop._h2",
    "Prop._h2_std_error",
    "Enrichment",
    "Enrichment_std_error",
    "Enrichment_p",
    "Coefficient",
    "Coefficient_std_error",
    "Coefficient_z-score",
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--annotations",
        default="",
        help="Optional comma-separated annotation names to retain",
    )
    parser.add_argument(
        "--exclude-cell",
        action="append",
        default=[],
        help="Cell name to exclude; may be supplied more than once",
    )
    parser.add_argument(
        "--expected-rows",
        type=int,
        default=0,
        help="Fail unless exactly this many result rows are collected",
    )
    args = parser.parse_args()

    selected_annotations = {
        value.strip() for value in args.annotations.split(",") if value.strip()
    }
    excluded_cells = set(args.exclude_cell)
    stem_meta: dict[str, dict[str, str]] = {}
    with args.manifest.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if selected_annotations and row["annotation"] not in selected_annotations:
                continue
            if row["cell"] in excluded_cells:
                continue
            stem_meta[row["stem"]] = row

    rows: list[dict[str, str]] = []
    for result_path in sorted(args.results_dir.glob("*_ldsc.results")):
        match = RESULT_RE.match(result_path.name)
        if not match:
            continue
        trait = match.group("trait")
        stem = match.group("annotation")
        metadata = stem_meta.get(stem)
        if metadata is None:
            continue
        with result_path.open(encoding="utf-8", errors="replace", newline="") as handle:
            for result in csv.DictReader(handle, delimiter="\t"):
                category = result.get("Category", "")
                if not category.startswith(f"{stem}L2"):
                    continue
                row = {
                    "trait": trait,
                    "cell": metadata["cell"],
                    "cell_slug": metadata["cell_slug"],
                    "annotation": metadata["annotation"],
                    "stem": stem,
                    "category": category,
                    **{metric: result.get(metric, "") for metric in METRICS},
                    "results_path": str(result_path),
                }
                rows.append(row)

    if args.expected_rows and len(rows) != args.expected_rows:
        raise RuntimeError(
            f"Expected {args.expected_rows} rows after filtering, found {len(rows)}"
        )

    columns = (
        "trait",
        "cell",
        "cell_slug",
        "annotation",
        "stem",
        "category",
        *METRICS,
        "results_path",
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Collected {len(rows)} rows into {args.output}")


if __name__ == "__main__":
    main()
