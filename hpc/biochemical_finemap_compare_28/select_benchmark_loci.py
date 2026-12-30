#!/usr/bin/env python3
"""Select a prespecified, resource-bounded cross-trait benchmark."""

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--qc-output", required=True, type=Path)
    parser.add_argument("--top-per-trait", type=int, default=3)
    parser.add_argument("--min-variants", type=int, default=50)
    parser.add_argument("--max-variants", type=int, default=15_000)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    with args.manifest.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise SystemExit(f"No loci in {args.manifest}")

    by_trait = defaultdict(list)
    qc = Counter()
    for row in rows:
        n_variants = int(row["n_variants_raw"])
        if n_variants < args.min_variants:
            qc["excluded_too_few_variants"] += 1
            continue
        if n_variants > args.max_variants:
            qc["excluded_too_many_variants"] += 1
            continue
        by_trait[row["trait"]].append(row)
    selected = []
    for trait in sorted(by_trait):
        ranked = sorted(
            by_trait[trait],
            key=lambda row: (-float(row["lead_log10p"]), int(row["chrom"]), int(row["start"])),
        )
        selected.extend(ranked[: args.top_per_trait])
        qc["traits_represented"] += 1
    selected.sort(key=lambda row: (row["trait"], -float(row["lead_log10p"])))
    qc["input_loci"] = len(rows)
    qc["selected_loci"] = len(selected)
    qc["top_per_trait"] = args.top_per_trait

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0])
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for task_id, row in enumerate(selected):
            writer.writerow({**row, "task_id": task_id})
    with args.qc_output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        for metric in sorted(qc):
            writer.writerow([metric, qc[metric]])
    print(f"Selected {len(selected)} benchmark loci across {qc['traits_represented']} traits")


if __name__ == "__main__":
    main()
