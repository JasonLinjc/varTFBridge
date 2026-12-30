#!/usr/bin/env python3
"""Stream-compare the new hg38 MCH GWFM result with the archived hg19 run."""

import argparse
import csv
import heapq
import io
import math
import tarfile
from pathlib import Path


def update_heap(heap, size, pip, snp):
    item = (pip, snp)
    if len(heap) < size:
        heapq.heappush(heap, item)
    elif item > heap[0]:
        heapq.heapreplace(heap, item)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--new-snpres", required=True, type=Path)
    parser.add_argument("--old-archive", required=True, type=Path)
    parser.add_argument("--old-member", required=True)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    thresholds = (0.1, 0.5, 0.9)
    old_sets = {threshold: set() for threshold in thresholds}
    new_sets = {threshold: set() for threshold in thresholds}
    old_heaps = {100: [], 1000: []}
    new_heaps = {100: [], 1000: []}

    n = 0
    zero_position = 0
    sum_old = sum_new = sum_old2 = sum_new2 = sum_cross = 0.0
    sum_abs_diff = max_abs_diff = 0.0

    with tarfile.open(args.old_archive, "r:gz") as archive, args.new_snpres.open() as new_handle:
        old_binary = archive.extractfile(args.old_member)
        if old_binary is None:
            raise SystemExit(f"Missing archive member: {args.old_member}")
        old_handle = io.TextIOWrapper(old_binary)
        old_header = old_handle.readline().split()
        new_header = new_handle.readline().split()
        for required in ("Name", "PIP"):
            if required not in old_header or required not in new_header:
                raise SystemExit(f"Missing {required} in snpRes headers")
        if "Position" not in new_header:
            raise SystemExit("Missing Position in new snpRes header")

        old_name_index = old_header.index("Name")
        old_pip_index = old_header.index("PIP")
        new_name_index = new_header.index("Name")
        new_pip_index = new_header.index("PIP")
        new_position_index = new_header.index("Position")

        old_iterator = iter(old_handle)
        for n, new_line in enumerate(new_handle, start=1):
            try:
                old_line = next(old_iterator)
            except StopIteration as error:
                raise SystemExit("Archived hg19 snpRes ended early") from error
            old_fields = old_line.split()
            new_fields = new_line.split()
            old_name = old_fields[old_name_index]
            new_name = new_fields[new_name_index]
            if old_name != new_name:
                raise SystemExit(f"SNP-order mismatch at row {n}: {old_name} != {new_name}")

            old_pip = float(old_fields[old_pip_index])
            new_pip = float(new_fields[new_pip_index])
            if int(new_fields[new_position_index]) == 0:
                zero_position += 1
            sum_old += old_pip
            sum_new += new_pip
            sum_old2 += old_pip * old_pip
            sum_new2 += new_pip * new_pip
            sum_cross += old_pip * new_pip
            difference = abs(old_pip - new_pip)
            sum_abs_diff += difference
            max_abs_diff = max(max_abs_diff, difference)

            for threshold in thresholds:
                if old_pip >= threshold:
                    old_sets[threshold].add(old_name)
                if new_pip >= threshold:
                    new_sets[threshold].add(new_name)
            for size in old_heaps:
                update_heap(old_heaps[size], size, old_pip, old_name)
                update_heap(new_heaps[size], size, new_pip, new_name)

        if next(old_iterator, None) is not None:
            raise SystemExit("Archived hg19 snpRes has extra rows")

    numerator = n * sum_cross - sum_old * sum_new
    denominator = math.sqrt(
        (n * sum_old2 - sum_old * sum_old) *
        (n * sum_new2 - sum_new * sum_new)
    )
    pearson = numerator / denominator if denominator else float("nan")

    metrics = [
        ("variants_compared", n),
        ("new_zero_position", zero_position),
        ("pip_pearson", f"{pearson:.8g}"),
        ("pip_mean_absolute_difference", f"{sum_abs_diff / n:.8g}"),
        ("pip_max_absolute_difference", f"{max_abs_diff:.8g}"),
    ]
    for threshold in thresholds:
        old_set = old_sets[threshold]
        new_set = new_sets[threshold]
        union = old_set | new_set
        metrics.extend(
            [
                (f"old_pip_ge_{threshold}", len(old_set)),
                (f"new_pip_ge_{threshold}", len(new_set)),
                (f"overlap_pip_ge_{threshold}", len(old_set & new_set)),
                (
                    f"jaccard_pip_ge_{threshold}",
                    f"{len(old_set & new_set) / len(union):.8g}" if union else "1",
                ),
            ]
        )
    for size in old_heaps:
        old_top = {snp for _, snp in old_heaps[size]}
        new_top = {snp for _, snp in new_heaps[size]}
        metrics.append((f"top_{size}_overlap", len(old_top & new_top)))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        writer.writerows(metrics)
    print(f"Compared {n} variants: {args.output}")


if __name__ == "__main__":
    main()
