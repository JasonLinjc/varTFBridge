#!/usr/bin/env python3
"""Merge FootTrack BINDetect bound motif intervals into BED annotations."""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path


def read_samples(path: Path) -> dict[str, list[str]]:
    result: dict[str, list[str]] = defaultdict(list)
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            result[row["cell_line"]].append(row["run"])
    return result


def merge_records(records: list[tuple[str, int, int, str]]) -> list[tuple]:
    records.sort(key=lambda item: (item[0], item[1], item[2]))
    merged = []
    for chrom, start, end, label in records:
        if not merged or chrom != merged[-1][0] or start > merged[-1][2]:
            merged.append([chrom, start, end, {label}])
        else:
            merged[-1][2] = max(merged[-1][2], end)
            merged[-1][3].add(label)
    return [(chrom, start, end, len(labels), ",".join(sorted(labels))) for chrom, start, end, labels in merged]


def load_bound_beds(bindetect_dir: Path, runs: set[str]) -> tuple[list[tuple], dict[str, list[tuple]]]:
    all_records = []
    by_run: dict[str, list[tuple]] = defaultdict(list)
    for path in bindetect_dir.glob("*/beds/*_bound.bed"):
        stem = path.name.removesuffix("_bound.bed")
        matching_run = next((run for run in runs if stem.endswith(f"_{run}")), None)
        if matching_run is None:
            continue
        tf_name = path.parent.parent.name
        with path.open(errors="replace") as handle:
            for line in handle:
                fields = line.rstrip().split("\t")
                if len(fields) < 3 or not fields[0].startswith("chr"):
                    continue
                try:
                    start, end = int(fields[1]), int(fields[2])
                except ValueError:
                    continue
                if end <= start:
                    continue
                record = (fields[0], start, end, tf_name)
                all_records.append(record)
                by_run[matching_run].append(record)
    return all_records, by_run


def write_bed(path: Path, records: list[tuple]) -> None:
    with path.open("w") as handle:
        for record in records:
            handle.write("\t".join(map(str, record)) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-root", type=Path, required=True)
    args = parser.parse_args()

    samples = read_samples(args.work_root / "workflow" / "samples.tsv")
    summary = {}
    cross_cell_records = []

    for cell, runs in samples.items():
        cell_dir = args.work_root / "results" / cell
        out_dir = cell_dir / "merged_footprints"
        out_dir.mkdir(parents=True, exist_ok=True)
        all_records, by_run = load_bound_beds(cell_dir / "bindetect", set(runs))

        union = merge_records(all_records)
        write_bed(out_dir / f"{cell}.FootTrack_bound_union.bed", union)
        cross_cell_records.extend((c, s, e, cell) for c, s, e, *_ in union)

        run_counts = {}
        for run in runs:
            run_union = merge_records(by_run.get(run, []))
            write_bed(out_dir / f"{run}.FootTrack_bound_union.bed", run_union)
            run_counts[run] = len(run_union)

        summary[cell] = {
            "bound_bed_rows_before_merge": len(all_records),
            "merged_cell_union_intervals": len(union),
            "merged_run_intervals": run_counts,
        }

    merged_dir = args.work_root / "results" / "merged"
    merged_dir.mkdir(parents=True, exist_ok=True)
    cross_union = merge_records(cross_cell_records)
    write_bed(merged_dir / "HepG2_K562.FootTrack_bound_union.bed", cross_union)
    summary["cross_cell_union_intervals"] = len(cross_union)
    (merged_dir / "FootTrack_merge_qc.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
