#!/usr/bin/env python3
"""Shared data utilities for FOODIE AlphaGenome fine-tuning.

The FOODIE release contains positive footprint intervals and NDR intervals that
define where a footprint could have been observed.  This module converts those
sparse intervals into 128-bp labels for a sequence window:

* target = 1 when a bin overlaps a called footprint;
* mask = 1 when enough of a bin is covered by an NDR;
* every positive target is forced into the mask.

Keeping target and mask separate prevents unassayed sequence from becoming an
implicit negative class.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Iterator, Mapping, Sequence

import numpy as np


FOOTPRINT_SUFFIX = "_NDR_Called_Footprints.bed"
NDR_SUFFIX = "_NDR.bed"


def natural_chrom_key(chromosome: str) -> tuple[int, str]:
    """Sort canonical chromosomes naturally and place other contigs last."""
    value = chromosome.removeprefix("chr")
    if value.isdigit():
        return int(value), ""
    special = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    return special.get(value, 10_000), value


def parse_cells(value: str | None) -> list[str] | None:
    """Parse a comma-separated cell list, preserving user order."""
    if value is None:
        return None
    cells = [item.strip() for item in value.split(",") if item.strip()]
    if not cells:
        raise ValueError("--cells did not contain any cell names")
    if len(cells) != len(set(cells)):
        raise ValueError("--cells contains duplicate names")
    return cells


def discover_track_pairs(
    footprints_dir: str | Path,
    ndr_dir: str | Path,
    cells: Sequence[str] | None = None,
) -> list[tuple[str, Path, Path]]:
    """Return matched ``(cell, footprint_path, ndr_path)`` records."""
    footprints_dir = Path(footprints_dir)
    ndr_dir = Path(ndr_dir)
    footprint_paths = {
        path.name[: -len(FOOTPRINT_SUFFIX)]: path
        for path in footprints_dir.glob(f"*{FOOTPRINT_SUFFIX}")
    }
    ndr_paths = {
        path.name[: -len(NDR_SUFFIX)]: path
        for path in ndr_dir.glob(f"*{NDR_SUFFIX}")
    }

    requested = list(cells) if cells is not None else sorted(footprint_paths)
    if not requested:
        raise FileNotFoundError(f"No footprint tracks found in {footprints_dir}")

    missing_footprints = [cell for cell in requested if cell not in footprint_paths]
    missing_ndrs = [cell for cell in requested if cell not in ndr_paths]
    if missing_footprints or missing_ndrs:
        messages = []
        if missing_footprints:
            messages.append(f"missing footprint tracks: {', '.join(missing_footprints)}")
        if missing_ndrs:
            messages.append(f"missing NDR tracks: {', '.join(missing_ndrs)}")
        raise FileNotFoundError("; ".join(messages))

    return [(cell, footprint_paths[cell], ndr_paths[cell]) for cell in requested]


def iter_bed_intervals(path: str | Path) -> Iterator[tuple[str, int, int]]:
    """Yield valid BED-like intervals while tolerating either header style."""
    with Path(path).open() as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                raise ValueError(f"{path}:{line_number}: expected at least 3 columns")
            try:
                start = int(fields[1])
                end = int(fields[2])
            except ValueError:
                # FOODIE footprint files use an un-commented header.
                if line_number == 1 or fields[0].lower() in {"chrom", "chromosome"}:
                    continue
                raise ValueError(
                    f"{path}:{line_number}: start/end are not integers"
                ) from None
            if start < 0 or end <= start:
                raise ValueError(f"{path}:{line_number}: invalid interval {start}-{end}")
            yield fields[0], start, end


def read_fai(path: str | Path) -> dict[str, int]:
    """Read chromosome lengths from a FASTA index."""
    sizes: dict[str, int] = {}
    with Path(path).open() as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                raise ValueError(f"{path}:{line_number}: malformed FASTA index")
            sizes[fields[0]] = int(fields[1])
    if not sizes:
        raise ValueError(f"No chromosome sizes found in {path}")
    return sizes


def merge_intervals(intervals: Iterable[tuple[int, int]]) -> np.ndarray:
    """Merge overlapping (but not merely adjacent) intervals."""
    ordered = sorted(intervals)
    if not ordered:
        return np.empty((0, 2), dtype=np.int64)
    merged: list[list[int]] = [[ordered[0][0], ordered[0][1]]]
    for start, end in ordered[1:]:
        previous = merged[-1]
        if start < previous[1]:
            previous[1] = max(previous[1], end)
        else:
            merged.append([start, end])
    return np.asarray(merged, dtype=np.int64)


def load_interval_arrays(
    path: str | Path,
    chromosome_sizes: Mapping[str, int] | None = None,
) -> dict[str, np.ndarray]:
    """Load and merge a BED-like file into per-chromosome NumPy arrays."""
    records: dict[str, list[tuple[int, int]]] = {}
    for chrom, start, end in iter_bed_intervals(path):
        if chromosome_sizes is not None:
            size = chromosome_sizes.get(chrom)
            if size is None:
                continue
            start = max(0, start)
            end = min(size, end)
            if end <= start:
                continue
        records.setdefault(chrom, []).append((start, end))
    return {chrom: merge_intervals(values) for chrom, values in records.items()}


def overlapping_intervals(
    intervals: np.ndarray,
    start: int,
    end: int,
) -> np.ndarray:
    """Select merged intervals overlapping ``[start, end)``."""
    if intervals.size == 0:
        return intervals
    starts = intervals[:, 0]
    left = int(np.searchsorted(starts, start, side="left"))
    if left > 0 and intervals[left - 1, 1] > start:
        left -= 1
    right = int(np.searchsorted(starts, end, side="left"))
    return intervals[left:right]


def rasterize_coverage(
    intervals: np.ndarray,
    window_start: int,
    window_end: int,
    bin_size: int,
) -> np.ndarray:
    """Return covered base pairs per bin for one genomic window."""
    width = window_end - window_start
    if width <= 0 or width % bin_size:
        raise ValueError("window width must be positive and divisible by bin_size")
    coverage = np.zeros(width // bin_size, dtype=np.uint16)
    for interval_start, interval_end in overlapping_intervals(
        intervals, window_start, window_end
    ):
        clipped_start = max(int(interval_start), window_start)
        clipped_end = min(int(interval_end), window_end)
        first_bin = (clipped_start - window_start) // bin_size
        last_bin = (clipped_end - 1 - window_start) // bin_size
        for bin_index in range(first_bin, last_bin + 1):
            bin_start = window_start + bin_index * bin_size
            bin_end = bin_start + bin_size
            overlap = min(clipped_end, bin_end) - max(clipped_start, bin_start)
            coverage[bin_index] = min(
                bin_size, int(coverage[bin_index]) + max(0, overlap)
            )
    return coverage


@dataclass(frozen=True)
class FoodieTrack:
    """In-memory interval index for one FOODIE cell line."""

    cell: str
    footprints: Mapping[str, np.ndarray]
    ndrs: Mapping[str, np.ndarray]


class FoodieTrackIndex:
    """Rasterize all selected FOODIE tracks for AlphaGenome windows."""

    def __init__(self, tracks: Sequence[FoodieTrack]):
        if not tracks:
            raise ValueError("At least one FOODIE track is required")
        self.tracks = list(tracks)
        self.track_names = [track.cell for track in tracks]

    @classmethod
    def from_directories(
        cls,
        footprints_dir: str | Path,
        ndr_dir: str | Path,
        cells: Sequence[str] | None = None,
        chromosome_sizes: Mapping[str, int] | None = None,
    ) -> "FoodieTrackIndex":
        tracks = []
        for cell, footprint_path, ndr_path in discover_track_pairs(
            footprints_dir, ndr_dir, cells
        ):
            tracks.append(
                FoodieTrack(
                    cell=cell,
                    footprints=load_interval_arrays(footprint_path, chromosome_sizes),
                    ndrs=load_interval_arrays(ndr_path, chromosome_sizes),
                )
            )
        return cls(tracks)

    def rasterize(
        self,
        chrom: str,
        start: int,
        end: int,
        bin_size: int = 128,
        min_ndr_overlap_bp: int = 32,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Return ``(targets, masks)`` with shape ``(bins, tracks)``."""
        if not 1 <= min_ndr_overlap_bp <= bin_size:
            raise ValueError("min_ndr_overlap_bp must be between 1 and bin_size")
        n_bins = (end - start) // bin_size
        targets = np.zeros((n_bins, len(self.tracks)), dtype=np.float32)
        masks = np.zeros_like(targets)

        empty = np.empty((0, 2), dtype=np.int64)
        for track_index, track in enumerate(self.tracks):
            ndr_coverage = rasterize_coverage(
                track.ndrs.get(chrom, empty), start, end, bin_size
            )
            footprint_coverage = rasterize_coverage(
                track.footprints.get(chrom, empty), start, end, bin_size
            )
            positive = footprint_coverage > 0
            eligible = ndr_coverage >= min_ndr_overlap_bp
            eligible |= positive
            targets[:, track_index] = positive.astype(np.float32)
            masks[:, track_index] = eligible.astype(np.float32)
        return targets, masks


def read_windows(path: str | Path) -> list[tuple[str, int, int]]:
    """Read the first three columns of a prepared window BED."""
    return list(iter_bed_intervals(path))
