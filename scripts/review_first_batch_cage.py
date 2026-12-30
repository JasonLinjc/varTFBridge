#!/usr/bin/env python3
"""Read existing K562 CAGE at four inserts; no source refresh or genome-wide job."""

import argparse
import csv
import hashlib
import json
from pathlib import Path


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(2**20), b""):
            h.update(chunk)
    return h.hexdigest()


def main(args):
    data = json.loads(args.fragments.read_text())
    variants = data["variants"]
    windows = [(v["chrom"], v["start0"]-250, v["end0"]+250) for v in variants]
    windows += [(r["chrom"], r["tss0"]-100, r["tss0"]+101)
                for r in data["annotation_transcripts"] if "MANE_Select" in r["tags"]]
    with (args.cage / "build/library_sizes.tsv").open() as handle:
        libraries = [r for r in csv.DictReader(handle, delimiter="\t") if r["cell"] == "K562"]
    assert len(libraries) == 3
    sizes = {int(r["replicate"]): int(r["library_tags"]) for r in libraries}
    peaks = {}
    sources = []
    for rep in (1, 2, 3):
        path = args.cage / f"build/K562.rep{rep}.peak_counts.bed"
        sources.append(dict(path=str(path), sha256=sha256(path), size=path.stat().st_size))
        with path.open() as handle:
            for line in handle:
                f = line.rstrip().split("\t")
                chrom, start, end = f[0], int(f[1]), int(f[2])
                if not any(chrom == c and start < b and a < end for c, a, b in windows):
                    continue
                key = tuple(f[:9])
                row = peaks.setdefault(key, dict(chrom=chrom, start0=start, end0=end, name=f[3],
                                                 strand=f[5], count_by_rep={}, tpm_by_rep={}))
                row["count_by_rep"][str(rep)] = float(f[9])
                row["tpm_by_rep"][str(rep)] = float(f[9])/sizes[rep]*1e6
    rows = []
    for row in peaks.values():
        assert len(row["count_by_rep"]) == 3
        row["active_ge1tpm_in_2reps"] = sum(x >= 1 for x in row["tpm_by_rep"].values()) >= 2
        row["overlaps_inserts"] = [v["rsid"] for v in variants if row["chrom"] == v["chrom"]
                                   and row["start0"] < v["end0"] and v["start0"] < row["end0"]]
        row["same_strand_MANE_TSS_in_peak"] = [r["transcript_id"] for r in data["annotation_transcripts"]
                                                if "MANE_Select" in r["tags"] and row["chrom"] == r["chrom"]
                                                and row["strand"] == r["strand"]
                                                and row["start0"] <= r["tss0"] < row["end0"]]
        rows.append(row)
    output = dict(date="2026-10-22", source_root=str(args.cage),
                  selection="four inserts +/-250 bp and ten MANE TSS +/-100 bp; existing robust-peak counts",
                  active_definition="TPM>=1 in >=2/3 K562 biological replicates; inherited threshold, not absence test",
                  sources=sources, library_sizes=sizes, peaks=rows,
                  limitation="CAGE peak intervals, not a newly measured TSS in the planned K562 stock; no peak or subthreshold counts do not prove no transcription")
    args.out.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")
    for v in variants:
        print(v["rsid"], [r for r in rows if v["rsid"] in r["overlaps_inserts"]], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fragments", type=Path, required=True)
    p.add_argument("--cage", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    main(p.parse_args())
