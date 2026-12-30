#!/usr/bin/env python3
"""Prepare matched-pipeline HepG2 DNase FP10 and cell-matched clustered ChIP."""

import csv
import gzip
import hashlib
import json
from pathlib import Path
import tempfile

from compare_k562_fp10_chip_overlap import AUTOSOMES, run_to_file, sha256


ROOT = Path(__file__).resolve().parents[1]


def main():
    inputs = ROOT / "data/HepG2_fp10_chip_comparison"
    sizes = inputs / "hg38.chrom.sizes"
    # Validate against the canonical chromosome 1 length, not the old local
    # hg38_genome_sizes.txt, whose values differ from the HPC reference.
    with sizes.open() as handle:
        lengths = {f[0]: int(f[1]) for line in handle if (f := line.split())}
    if lengths.get("chr1") != 248956422:
        raise ValueError("Unexpected hg38 chromosome sizes")
    manifest = []
    with tempfile.TemporaryDirectory(prefix="hepg2_dnase_fp10_") as temp:
        work = Path(temp)
        for accession, replicate in (("ENCFF176SWF", 1), ("ENCFF313NJX", 2)):
            source = inputs / f"{accession}.bed.gz"
            metadata_path = inputs / f"{accession}.json"
            with metadata_path.open() as handle:
                metadata = json.load(handle)
            if (metadata["assembly"] != "GRCh38"
                    or metadata["biosample_ontology"]["term_name"] != "HepG2"
                    or metadata["assay_term_name"] != "DNase-seq"
                    or metadata["status"] != "released"
                    or metadata["output_type"] != "footprints"
                    or metadata["dataset"] != "/experiments/ENCSR149XIL/"
                    or metadata["biological_replicates"] != [replicate]
                    or metadata["analysis_step_version"]["name"] != "dnase-footprinting-step-v-1-0"):
                raise ValueError(f"Unexpected metadata: {accession}")
            with source.open("rb") as handle:
                md5 = hashlib.md5(handle.read()).hexdigest()
            if md5 != metadata["md5sum"]:
                raise ValueError(f"ENCODE checksum mismatch: {accession}")
            raw = work / f"{accession}.raw.bed"
            source_count, autosomal_count = 0, 0
            with gzip.open(source, "rt") as handle, raw.open("w") as output:
                for line in handle:
                    fields = line.split()
                    source_count += 1
                    if fields[0] in AUTOSOMES:
                        start, end = int(fields[1]), int(fields[2])
                        if not 0 <= start < end <= lengths[fields[0]]:
                            raise ValueError(f"Invalid source interval: {line}")
                        output.write("\t".join(fields[:3]) + "\n")
                        autosomal_count += 1
            reported_count = metadata["quality_metrics"][0]["footprint_count"]
            if source_count != reported_count:
                raise ValueError(f"Source footprint count mismatch: {accession}")
            extended = work / f"{accession}.extended.bed"
            ordered = work / f"{accession}.sorted.bed"
            run_to_file(["bedtools", "slop", "-i", str(raw), "-g", str(sizes), "-b", "10"], extended)
            run_to_file(["bedtools", "sort", "-i", str(extended), "-g", str(sizes)], ordered)
            stem = f"HepG2.DNaseFP.{accession}.FP10.hg38"
            destination = inputs / f"{stem}.bed3"
            run_to_file(["bedtools", "merge", "-i", str(ordered)], destination)
            intervals, bp = 0, 0
            with destination.open() as handle:
                for line in handle:
                    fields = line.split()
                    intervals += 1
                    bp += int(fields[2]) - int(fields[1])
            manifest.append({"cell": "HepG2", "annotation": "DNaseFP10",
                             "stem": stem, "accession": accession, "replicate": replicate,
                             "source_url": "https://www.encodeproject.org" + metadata["href"],
                             "source_intervals": source_count,
                             "autosomal_source_intervals": autosomal_count,
                             "output_intervals": intervals, "output_bp": bp,
                             "source_sha256": sha256(source), "source_md5": md5,
                             "sha256": sha256(destination), "extension_each_side_bp": 10,
                             "metadata_sha256": sha256(metadata_path),
                             "chrom_sizes_sha256": sha256(sizes),
                             "qc_warning": "low spot score"})
            print(json.dumps(manifest[-1]), flush=True)
    with (inputs / "dnase_manifest.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(manifest[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(manifest)

    # Keep clusters shared with other cell types, as in the K562 reference.
    source = ROOT / "data/TF_ChIP/encRegTfbsClusteredWithCells.hg38.bed.gz"
    destination = ROOT / "data/TF_ChIP/encRegTfbsClusteredWithCells.HepG2.hg38.bed"
    counts, tfs, multiple_cells = 0, set(), 0
    with gzip.open(source, "rt") as handle, destination.open("w") as output:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 6 and "HepG2" in fields[5].split(","):
                output.write(line)
                counts += 1
                tfs.add(fields[3])
                multiple_cells += len(fields[5].split(",")) > 1
    if not counts:
        raise ValueError("No HepG2 ChIP records selected")
    provenance = {"source": str(source), "source_sha256": sha256(source),
                  "output": str(destination), "sha256": sha256(destination),
                  "selection": "HepG2 is an exact token in comma-separated Cell field (column 6)",
                  "records_all_chromosomes": counts, "unique_tf_labels": len(tfs),
                  "records_shared_with_other_cells": multiple_cells}
    with (inputs / "chip_selection.json").open("w") as handle:
        json.dump(provenance, handle, indent=2)
        handle.write("\n")
    print(json.dumps(provenance), flush=True)


if __name__ == "__main__":
    main()
