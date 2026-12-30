#!/usr/bin/env python3
"""Build conservative AlphaGenome candidates for unresolved GWFM indels.

If exactly one GWFM allele reproduces hg38 at the exported position, that
orientation is resolved.  If both alleles reproduce hg38 (common in tandem
repeats), emit both biologically distinct edits and retain the ambiguity label.
"""

import argparse
import json
from pathlib import Path

import polars as pl
import pysam


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    frame = pl.read_csv(args.input, separator="\t")
    fasta = pysam.FastaFile(str(args.fasta))
    candidates, audit = [], []
    for row in frame.iter_rows(named=True):
        chrom, position = str(row["chrom"]), int(row["pos"])
        allele1 = row["representative_A1"].upper()
        allele2 = row["representative_A2"].upper()
        orientations = []
        for label, ref, alt in [
            ("a1_as_ref", allele1, allele2),
            ("a2_as_ref", allele2, allele1),
        ]:
            observed = fasta.fetch(
                f"chr{chrom}", position - 1, position - 1 + len(ref)).upper()
            if observed == ref:
                orientations.append((label, ref, alt))
        if not orientations:
            status = "no_hg38_reference_match"
        elif len(orientations) == 1:
            status = "unique_hg38_ref"
        else:
            status = "dual_repeat_candidates"
        audit.append({
            **row,
            "candidate_status": status,
            "candidate_count": len(orientations),
        })
        for label, ref, alt in orientations:
            candidates.append({
                **row,
                "ref": ref,
                "alt": alt,
                "ref_alt_source": (
                    "hg38_unique_reference_match" if len(orientations) == 1
                    else "hg38_dual_repeat_candidate"
                ),
                "candidate_status": status,
                "candidate_direction": label,
            })

    output = pl.DataFrame(candidates)
    assert output.select("chrom", "pos", "ref", "alt").unique().height == output.height
    args.output.parent.mkdir(parents=True, exist_ok=True)
    output.write_parquet(args.output, compression="zstd")
    pl.DataFrame(audit).write_csv(args.output.with_suffix(".audit.tsv"), separator="\t")
    summary = (pl.DataFrame(audit).group_by("candidate_status").len()
               .sort("candidate_status").to_dicts())
    print(json.dumps({"source_variants": frame.height,
                      "candidate_variants": output.height,
                      "status": summary}))


if __name__ == "__main__":
    main()
