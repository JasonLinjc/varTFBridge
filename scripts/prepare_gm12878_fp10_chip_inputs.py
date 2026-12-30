#!/usr/bin/env python3
"""Extend the validated GM12878 ENCFF219AYP DNase footprint union by ±10 bp."""

import csv
import json
from pathlib import Path
import tempfile

from compare_k562_fp10_chip_overlap import prepare_bed, run_to_file, sha256


ROOT = Path(__file__).resolve().parents[1]


def main():
    inputs = ROOT / "data/GM12878_fp10_chip_comparison"
    source = inputs / "DNASEFP29.GM12878.DNaseFP.ENCFF219AYP.hg38.bed3"
    sizes = inputs / "hg38.chrom.sizes"
    with (inputs / "dnase_raw_manifest.tsv").open() as handle:
        matches = [r for r in csv.DictReader(handle, delimiter="\t")
                   if r["cell"] == "GM12878" and r["annotation"] == "DNaseFP"]
    if len(matches) != 1 or sha256(source) != matches[0]["sha256"]:
        raise ValueError("Raw DNase BED does not match the HPC source manifest")
    with sizes.open() as handle:
        lengths = {f[0]: int(f[1]) for line in handle if (f := line.split())}
    if lengths.get("chr1") != 248956422:
        raise ValueError("Unexpected hg38 chromosome sizes")
    stem = "GM12878.DNaseFP.ENCFF219AYP.FP10.hg38"
    destination = inputs / f"{stem}.bed3"
    with tempfile.TemporaryDirectory(prefix="gm12878_dnase_fp10_") as temp:
        work = Path(temp)
        raw_union, raw_count, raw_bp = prepare_bed(source, work, "raw")
        if raw_count != int(matches[0]["output_intervals"]) or raw_bp != int(matches[0]["output_bp"]):
            raise ValueError("Raw count/coverage differs from source manifest")
        # Independently check that this is the same annotation used by the
        # earlier GM12878 raw-footprint comparison.
        legacy = ROOT / "LDSC_20260202/data/GM12878_FOODIE_CA_hg38/GM12878.DNaseFP.ENCFF219AYP.bed"
        legacy_union, _, _ = prepare_bed(legacy, work, "legacy")
        if sha256(raw_union) != sha256(legacy_union):
            raise ValueError("HPC raw DNase annotation differs from the local legacy source")
        extended, ordered = work / "extended.bed", work / "sorted.bed"
        run_to_file(["bedtools", "slop", "-i", str(raw_union), "-g", str(sizes), "-b", "10"], extended)
        run_to_file(["bedtools", "sort", "-i", str(extended), "-g", str(sizes)], ordered)
        run_to_file(["bedtools", "merge", "-i", str(ordered)], destination)
        # Extension cannot remove any original footprint bases.
        lost = work / "lost.bed"
        run_to_file(["bedtools", "subtract", "-a", str(raw_union), "-b", str(destination)], lost)
        if lost.stat().st_size:
            raise ValueError("Extended annotation failed to retain original bases")
    intervals, bp = 0, 0
    with destination.open() as handle:
        for line in handle:
            chrom, start, end = line.split()
            start, end = int(start), int(end)
            if not 0 <= start < end <= lengths[chrom]:
                raise ValueError("Invalid extended interval")
            intervals += 1
            bp += end - start
    record = {"cell": "GM12878", "annotation": "DNaseFP10", "stem": stem,
              "source_file": str(source), "source_accession": "ENCFF219AYP",
              "source_url": "https://www.encodeproject.org/files/ENCFF219AYP/",
              "source_intervals": raw_count, "source_bp": raw_bp,
              "output_intervals": intervals, "output_bp": bp,
              "extension_each_side_bp": 10, "source_sha256": sha256(source),
              "sha256": sha256(destination), "chrom_sizes_sha256": sha256(sizes),
              "legacy_raw_union_matches": True}
    with (inputs / "dnase_manifest.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(record), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(record)
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
