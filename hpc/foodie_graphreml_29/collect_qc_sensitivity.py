#!/usr/bin/env python3
"""Collect and quality-check MPV/MSCV GraphREML sensitivity reruns."""

from __future__ import annotations

import csv
import math
import os
from pathlib import Path


WORK_ROOT = Path(os.environ["WORK_ROOT"])
CELLS = ("K562", "GM12878")
TRAITS = ("mpv", "mscv")
THRESHOLDS = (("chisq408", "408.112"), ("chisq200", "200"))


def main() -> None:
    rows: list[dict[str, str]] = []
    incomplete: list[str] = []
    for cell in CELLS:
        annotation = f"{cell}_new_FPraw"
        for trait in TRAITS:
            for threshold_tag, threshold in THRESHOLDS:
                prefix = (
                    WORK_ROOT
                    / "qc_results"
                    / f"{trait}.{annotation}.{threshold_tag}.xtrace500"
                )
                tall_path = Path(f"{prefix}.tall.csv")
                convergence_path = Path(f"{prefix}.convergence.csv")
                key = f"{cell}:{trait}:{threshold_tag}"
                if not tall_path.exists() or not convergence_path.exists():
                    incomplete.append(f"{key}:missing")
                    continue
                with convergence_path.open(encoding="utf-8", newline="") as handle:
                    convergence = next(csv.DictReader(handle))
                with tall_path.open(encoding="utf-8", newline="") as handle:
                    result_rows = list(csv.DictReader(handle))
                custom_name = f"{trait}.{annotation}.{threshold_tag}.xtrace500"
                custom = [row for row in result_rows if row["name"] == annotation]
                if not custom:
                    custom = [row for row in result_rows if row["name"] == custom_name]
                base = [row for row in result_rows if row["name"] == "base"]
                if len(custom) != 1 or len(base) != 1:
                    incomplete.append(f"{key}:annotation_row")
                    continue
                custom_row, base_row = custom[0], base[0]
                enrichment = float(custom_row["enrichment"])
                custom_h2 = float(custom_row["heritability"])
                custom_h2_se = float(custom_row["heritability_SE"])
                parameter = float(custom_row["parameter"])
                parameter_se = float(custom_row["parameter_SE"])
                base_h2 = float(base_row["heritability"])
                base_h2_se = float(base_row["heritability_SE"])
                flags: list[str] = []
                values = (
                    enrichment,
                    custom_h2,
                    custom_h2_se,
                    parameter,
                    parameter_se,
                    base_h2,
                    base_h2_se,
                )
                if not all(math.isfinite(value) for value in values):
                    flags.append("nonfinite")
                if convergence["converged"] != "True":
                    flags.append("not_converged")
                if not 0 < base_h2 < 1 or base_h2_se >= 1:
                    flags.append("implausible_base_h2")
                if custom_h2 < 0:
                    flags.append("negative_custom_h2")
                if abs(parameter) > 100 or parameter_se > 100:
                    flags.append("extreme_parameter")
                if enrichment < 1e-6 or enrichment > 500:
                    flags.append("extreme_enrichment")
                rows.append(
                    {
                        "cell": cell,
                        "trait": trait,
                        "chisq_threshold": threshold,
                        "xtrace_num_samples": "500",
                        "converged": convergence["converged"],
                        "num_iterations": convergence["num_iterations"],
                        "base_h2": f"{base_h2:.12g}",
                        "base_h2_SE": f"{base_h2_se:.12g}",
                        "enrichment": custom_row["enrichment"],
                        "enrichment_SE": custom_row["enrichment_SE"],
                        "enrichment_p": f'{10 ** float(custom_row["enrichment_log10pval"]):.12g}',
                        "custom_h2": custom_row["heritability"],
                        "custom_h2_SE": custom_row["heritability_SE"],
                        "parameter": custom_row["parameter"],
                        "parameter_SE": custom_row["parameter_SE"],
                        "qc_status": "PASS" if not flags else "FAIL",
                        "qc_flags": ",".join(flags),
                        "result_path": str(tall_path),
                    }
                )

    output_path = WORK_ROOT / "collect" / "MPV_MSCV_graphreml_qc_sensitivity.tsv"
    output_path.parent.mkdir(parents=True, exist_ok=True)
    columns = list(rows[0]) if rows else []
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        if columns:
            writer.writeheader()
            writer.writerows(rows)
    print(f"Collected {len(rows)}/8 QC sensitivity rows into {output_path}")
    if incomplete:
        raise RuntimeError("Incomplete runs: " + ", ".join(incomplete))
    failed = [f'{row["cell"]}:{row["trait"]}:{row["chisq_threshold"]}' for row in rows if row["qc_status"] != "PASS"]
    if failed:
        raise RuntimeError("Post-convergence QC failures: " + ", ".join(failed))
