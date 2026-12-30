#!/usr/bin/env python3
"""Prepare leakage-resistant FOODIE windows for AlphaGenome PyTorch.

Windows are assigned to train/validation/test by whole chromosome.  Only full
windows containing at least one NDR from a selected cell line are emitted.
"""

from __future__ import annotations

import argparse
import json
import os
import random
from pathlib import Path

from foodie_alphagenome_dataset import (
    discover_track_pairs,
    iter_bed_intervals,
    natural_chrom_key,
    parse_cells,
    read_fai,
)


DEFAULT_ROOT = Path("data/FOODIE_latest_260818/PanCell21_NDR_FP")


def parse_chromosomes(value: str) -> set[str]:
    chromosomes = {item.strip() for item in value.split(",") if item.strip()}
    if not chromosomes:
        raise ValueError("Chromosome list cannot be empty")
    return chromosomes


def collect_windows(
    track_pairs: list[tuple[str, Path, Path]],
    chromosome_sizes: dict[str, int],
    sequence_length: int,
) -> set[tuple[str, int, int]]:
    """Collect aligned full windows touched by at least one NDR."""
    windows: set[tuple[str, int, int]] = set()
    for _, _, ndr_path in track_pairs:
        for chrom, start, end in iter_bed_intervals(ndr_path):
            chrom_size = chromosome_sizes.get(chrom)
            if chrom_size is None:
                continue
            first_index = start // sequence_length
            last_index = (end - 1) // sequence_length
            for window_index in range(first_index, last_index + 1):
                window_start = window_index * sequence_length
                window_end = window_start + sequence_length
                if window_end <= chrom_size:
                    windows.add((chrom, window_start, window_end))
    return windows


def limit_windows(
    windows: list[tuple[str, int, int]],
    maximum: int | None,
    seed: int,
) -> list[tuple[str, int, int]]:
    if maximum is None or len(windows) <= maximum:
        return windows
    generator = random.Random(seed)
    return sorted(
        generator.sample(windows, maximum),
        key=lambda item: (natural_chrom_key(item[0]), item[1]),
    )


def write_bed(path: Path, windows: list[tuple[str, int, int]], split: str) -> None:
    with path.open("w") as handle:
        for chrom, start, end in windows:
            handle.write(f"{chrom}\t{start}\t{end}\t{split}\n")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--footprints-dir",
        type=Path,
        default=DEFAULT_ROOT / "footprints",
    )
    parser.add_argument("--ndr-dir", type=Path, default=DEFAULT_ROOT / "NDR")
    parser.add_argument("--genome-fai", type=Path, default=Path("data/reference/hg38.fa.fai"))
    parser.add_argument("--out-dir", type=Path, default=Path("data/foodie_alphagenome_pytorch"))
    parser.add_argument("--cells", help="Comma-separated subset; default: every matched cell")
    parser.add_argument("--sequence-length", type=int, default=131_072)
    parser.add_argument(
        "--val-chroms",
        default="chr3,chr12",
        help="Whole chromosomes reserved for validation",
    )
    parser.add_argument(
        "--test-chroms",
        default="chr1,chr8",
        help="Whole chromosomes reserved for final testing",
    )
    parser.add_argument(
        "--max-windows-per-split",
        type=int,
        help="Optional deterministic pilot cap for each split",
    )
    parser.add_argument("--seed", type=int, default=42)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    if args.sequence_length <= 0 or args.sequence_length & (args.sequence_length - 1):
        raise ValueError("--sequence-length must be a positive power of two")
    if args.max_windows_per_split is not None and args.max_windows_per_split <= 0:
        raise ValueError("--max-windows-per-split must be positive")

    cells = parse_cells(args.cells)
    val_chroms = parse_chromosomes(args.val_chroms)
    test_chroms = parse_chromosomes(args.test_chroms)
    overlap = val_chroms & test_chroms
    if overlap:
        raise ValueError(f"Validation and test chromosomes overlap: {sorted(overlap)}")

    chromosome_sizes = read_fai(args.genome_fai)
    track_pairs = discover_track_pairs(args.footprints_dir, args.ndr_dir, cells)
    all_windows = collect_windows(track_pairs, chromosome_sizes, args.sequence_length)
    track_interval_counts = {
        cell: {
            "footprints": sum(1 for _ in iter_bed_intervals(footprint_path)),
            "ndrs": sum(1 for _ in iter_bed_intervals(ndr_path)),
        }
        for cell, footprint_path, ndr_path in track_pairs
    }

    split_windows: dict[str, list[tuple[str, int, int]]] = {
        "train": [],
        "val": [],
        "test": [],
    }
    for window in sorted(all_windows, key=lambda item: (natural_chrom_key(item[0]), item[1])):
        chrom = window[0]
        if chrom in val_chroms:
            split = "val"
        elif chrom in test_chroms:
            split = "test"
        else:
            split = "train"
        split_windows[split].append(window)

    for offset, split in enumerate(("train", "val", "test")):
        split_windows[split] = limit_windows(
            split_windows[split], args.max_windows_per_split, args.seed + offset
        )
        if not split_windows[split]:
            raise ValueError(f"No windows assigned to the {split} split")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    for split, windows in split_windows.items():
        write_bed(args.out_dir / f"{split}.bed", windows, split)

    with (args.out_dir / "tracks.tsv").open("w") as handle:
        handle.write("cell\tfootprints\tndr\n")
        for cell, footprint_path, ndr_path in track_pairs:
            footprint_relative = os.path.relpath(
                footprint_path.resolve(), start=args.out_dir.resolve()
            )
            ndr_relative = os.path.relpath(
                ndr_path.resolve(), start=args.out_dir.resolve()
            )
            handle.write(
                f"{cell}\t{footprint_relative}\t{ndr_relative}\n"
            )

    manifest = {
        "format_version": 1,
        "sequence_length": args.sequence_length,
        "bin_size": 128,
        "cells": [record[0] for record in track_pairs],
        "genome_fai": str(args.genome_fai),
        "footprints_dir": str(args.footprints_dir),
        "ndr_dir": str(args.ndr_dir),
        "val_chromosomes": sorted(val_chroms, key=natural_chrom_key),
        "test_chromosomes": sorted(test_chroms, key=natural_chrom_key),
        "track_interval_counts": track_interval_counts,
        "window_counts": {split: len(values) for split, values in split_windows.items()},
        "pilot_cap_per_split": args.max_windows_per_split,
        "seed": args.seed,
    }
    with (args.out_dir / "manifest.json").open("w") as handle:
        json.dump(manifest, handle, indent=2)
        handle.write("\n")

    print(f"Prepared {len(track_pairs)} FOODIE cell tracks in {args.out_dir}")
    for split in ("train", "val", "test"):
        print(f"  {split}: {len(split_windows[split]):,} windows")


if __name__ == "__main__":
    main()
