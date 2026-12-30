#!/usr/bin/env python3
"""Summarize the matched five-annotation K562 29-trait S-LDSC benchmark."""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path


METHOD_NAMES = {
    "FP10": "New FOODIE FP+10",
    "DNase": "DNase",
    "ATAC": "ATAC",
    "DNaseFP10": "DNase FP+10",
    "ATACFP10": "ATAC FP+10",
}


def benjamini_hochberg(p_values: list[float]) -> list[float]:
    """Return Benjamini-Hochberg adjusted p-values in input order."""
    count = len(p_values)
    order = sorted(range(count), key=p_values.__getitem__)
    adjusted = [p_values[index] * count / rank for rank, index in enumerate(order, 1)]
    for index in range(count - 2, -1, -1):
        adjusted[index] = min(adjusted[index], adjusted[index + 1])
    result = [1.0] * count
    for index, value in zip(order, adjusted):
        result[index] = min(value, 1.0)
    return result


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Collected 145-row enrichment TSV")
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--traits", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    with args.input.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 145:
        raise ValueError(f"Expected 145 rows, found {len(rows)}")

    numeric_columns = (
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
    by_annotation: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        for column in numeric_columns:
            row[column] = float(row[column])
        by_annotation[str(row["annotation"])].append(row)

    expected = set(METHOD_NAMES)
    if set(by_annotation) != expected:
        raise ValueError(
            f"Expected annotations {sorted(expected)}, found {sorted(by_annotation)}"
        )

    for annotation_rows in by_annotation.values():
        q_values = benjamini_hochberg(
            [float(row["Enrichment_p"]) for row in annotation_rows]
        )
        coefficient_p_values = [
            math.erfc(abs(float(row["Coefficient_z-score"])) / math.sqrt(2))
            for row in annotation_rows
        ]
        coefficient_q_values = benjamini_hochberg(coefficient_p_values)
        for row, q_value, coefficient_p, coefficient_q in zip(
            annotation_rows,
            q_values,
            coefficient_p_values,
            coefficient_q_values,
        ):
            row["Enrichment_q_BH29"] = q_value
            row["Coefficient_p_two_sided"] = coefficient_p
            row["Coefficient_q_BH29"] = coefficient_q

    summary_rows = []
    for annotation, method_name in METHOD_NAMES.items():
        annotation_rows = by_annotation[annotation]
        enrichments = [float(row["Enrichment"]) for row in annotation_rows]
        top = min(annotation_rows, key=lambda row: float(row["Enrichment_p"]))
        summary_rows.append(
            {
                "method": method_name,
                "annotation": annotation,
                "prop_snps": float(annotation_rows[0]["Prop._SNPs"]),
                "median_enrichment": statistics.median(enrichments),
                "mean_enrichment": statistics.mean(enrichments),
                "positive_traits": sum(value > 0 for value in enrichments),
                "nominal_p_lt_0.05": sum(
                    float(row["Enrichment_p"]) < 0.05 for row in annotation_rows
                ),
                "bh_q_lt_0.05": sum(
                    float(row["Enrichment_q_BH29"]) < 0.05
                    for row in annotation_rows
                ),
                "positive_coefficient_z_gt_1.96": sum(
                    float(row["Coefficient_z-score"]) > 1.96
                    for row in annotation_rows
                ),
                "positive_coefficient_q_lt_0.05": sum(
                    float(row["Coefficient_z-score"]) > 0
                    and float(row["Coefficient_q_BH29"]) < 0.05
                    for row in annotation_rows
                ),
                "top_trait": top["trait"],
                "top_trait_enrichment": float(top["Enrichment"]),
                "top_trait_p": float(top["Enrichment_p"]),
                "top_trait_q": float(top["Enrichment_q_BH29"]),
            }
        )

    args.summary.parent.mkdir(parents=True, exist_ok=True)
    with args.summary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)

    trait_rows = []
    for annotation, method_name in METHOD_NAMES.items():
        for row in sorted(by_annotation[annotation], key=lambda item: str(item["trait"])):
            trait_rows.append(
                {
                    "method": method_name,
                    "annotation": annotation,
                    "trait": row["trait"],
                    "prop_snps": row["Prop._SNPs"],
                    "prop_h2": row["Prop._h2"],
                    "prop_h2_se": row["Prop._h2_std_error"],
                    "enrichment": row["Enrichment"],
                    "enrichment_se": row["Enrichment_std_error"],
                    "enrichment_p": row["Enrichment_p"],
                    "enrichment_q_BH29": row["Enrichment_q_BH29"],
                    "coefficient": row["Coefficient"],
                    "coefficient_se": row["Coefficient_std_error"],
                    "coefficient_z": row["Coefficient_z-score"],
                    "coefficient_p_two_sided": row["Coefficient_p_two_sided"],
                    "coefficient_q_BH29": row["Coefficient_q_BH29"],
                }
            )
    with args.traits.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(trait_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(trait_rows)


if __name__ == "__main__":
    main()
