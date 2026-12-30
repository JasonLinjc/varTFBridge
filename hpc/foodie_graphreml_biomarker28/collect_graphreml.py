#!/usr/bin/env python3
"""Collect converged HepG2 28-biochemical-trait GraphREML results."""

from __future__ import annotations

import csv
import math
import os
from pathlib import Path


WORK_ROOT = Path(os.environ["WORK_ROOT"])
WORKFLOW_ROOT = Path(os.environ["WORKFLOW_ROOT"])


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> None:
    traits = read_tsv(WORKFLOW_ROOT / "traits_28.tsv")
    annotations_file = Path(
        os.environ.get(
            "ANNOTATIONS_FILE", str(WORKFLOW_ROOT / "annotations_hepg2.tsv")
        )
    )
    annotation = read_tsv(annotations_file)[0]
    custom_name = Path(annotation["bed_name"]).stem
    rows: list[dict[str, str]] = []
    incomplete: list[str] = []

    for trait in traits:
        trait_name = trait["trait"]
        metadata = read_tsv(WORK_ROOT / "trait_meta" / f"{trait_name}.tsv")[0]
        prefix = WORK_ROOT / "results" / f'{trait_name}.{annotation["annotation"]}'
        result_path = Path(f"{prefix}.tall.csv")
        convergence_path = Path(f"{prefix}.convergence.csv")
        if not result_path.exists() or not convergence_path.exists():
            incomplete.append(f"{trait_name}:missing")
            continue
        with convergence_path.open(encoding="utf-8", newline="") as handle:
            convergence = next(csv.DictReader(handle))
        if convergence["converged"] != "True":
            incomplete.append(f"{trait_name}:not_converged")
            continue
        with result_path.open(encoding="utf-8", newline="") as handle:
            matches = [
                row for row in csv.DictReader(handle) if row["name"] == custom_name
            ]
        if len(matches) != 1:
            incomplete.append(f"{trait_name}:annotation_row")
            continue
        result = matches[0]
        rows.append(
            {
                "cell": annotation["cell"],
                "trait": trait_name,
                "annotation": annotation["annotation"],
                "sample_size": metadata["sample_size"],
                "intercept": metadata["intercept"],
                "enrichment": result["enrichment"],
                "enrichment_SE": result["enrichment_SE"],
                "enrichment_p": f'{math.pow(10.0, float(result["enrichment_log10pval"])):.12g}',
                "heritability": result["heritability"],
                "heritability_SE": result["heritability_SE"],
                "parameter": result["parameter"],
                "parameter_SE": result["parameter_SE"],
                "num_iterations": convergence["num_iterations"],
                "result_path": str(result_path),
            }
        )

    output_name = os.environ.get(
        "COLLECT_OUTPUT_NAME", "HepG2_new_FPraw_28biomarkers_graphreml.tsv"
    )
    output_path = WORK_ROOT / "collect" / output_name
    output_path.parent.mkdir(parents=True, exist_ok=True)
    columns = list(rows[0]) if rows else []
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        if columns:
            writer.writeheader()
            writer.writerows(rows)
    print(f"Collected {len(rows)}/28 converged rows into {output_path}")
    if incomplete:
        print("Incomplete models: " + ", ".join(incomplete))
        raise RuntimeError(f"Expected 28 converged rows; found {len(rows)}")


if __name__ == "__main__":
    main()
