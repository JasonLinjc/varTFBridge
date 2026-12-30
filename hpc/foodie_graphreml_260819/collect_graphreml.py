#!/usr/bin/env python3
"""Collect FOODIE graphREML custom-annotation rows."""

from __future__ import annotations

import csv
import math
import os
from pathlib import Path


WORK_ROOT = Path(
    os.environ.get(
        "WORK_ROOT",
        "/__vartfbridge__/ldsc/FOODIE_graphREML_260819",
    )
)
ANNOTATIONS_FILE = Path(
    os.environ.get(
        "ANNOTATIONS_FILE",
        str(WORK_ROOT / "workflow" / "annotations.tsv"),
    )
)
COLLECT_OUTPUT = Path(
    os.environ.get(
        "COLLECT_OUTPUT",
        str(WORK_ROOT / "collect" / "K562_new_old_graphreml.tsv"),
    )
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> None:
    traits = read_tsv(WORK_ROOT / "workflow" / "traits.tsv")
    annotations = read_tsv(ANNOTATIONS_FILE)
    rows: list[dict[str, str]] = []
    missing: list[str] = []

    for annotation in annotations:
        custom_name = Path(annotation["bed_name"]).stem
        for trait in traits:
            result_path = (
                WORK_ROOT / "results" / f'{trait["trait"]}.{annotation["annotation"]}.tall.csv'
            )
            convergence_path = result_path.with_name(
                result_path.name.replace(".tall.csv", ".convergence.csv")
            )
            if not result_path.exists() or not convergence_path.exists():
                missing.append(str(result_path))
                continue
            with convergence_path.open(encoding="utf-8", newline="") as handle:
                convergence = next(csv.DictReader(handle))
            with result_path.open(encoding="utf-8", newline="") as handle:
                result_rows = list(csv.DictReader(handle))
            matches = [row for row in result_rows if row["name"] == custom_name]
            if len(matches) != 1:
                raise RuntimeError(f"Expected one {custom_name} row in {result_path}")
            result = matches[0]
            log10p = float(result["enrichment_log10pval"])
            rows.append(
                {
                    "trait": trait["trait"],
                    "cohort": annotation["cohort"],
                    "annotation": annotation["kind"],
                    "model": annotation["annotation"],
                    "intercept": trait["intercept"],
                    "enrichment": result["enrichment"],
                    "enrichment_SE": result["enrichment_SE"],
                    "enrichment_p": f"{math.pow(10.0, log10p):.12g}",
                    "heritability": result["heritability"],
                    "heritability_SE": result["heritability_SE"],
                    "parameter": result["parameter"],
                    "parameter_SE": result["parameter_SE"],
                    "converged": convergence["converged"],
                    "num_iterations": convergence["num_iterations"],
                    "result_path": str(result_path),
                }
            )

    output_path = COLLECT_OUTPUT
    output_path.parent.mkdir(parents=True, exist_ok=True)
    columns = list(rows[0]) if rows else []
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        if columns:
            writer.writeheader()
            writer.writerows(rows)
    print(f"Collected {len(rows)} rows into {output_path}")
    if missing:
        raise RuntimeError(f"Missing {len(missing)} result files")


if __name__ == "__main__":
    main()
