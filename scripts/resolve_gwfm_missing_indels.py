#!/usr/bin/env python3
"""Resolve hg38 REF/ALT for missing GWFM variants using FASTA and Ensembl rsIDs."""
import argparse
import json
from pathlib import Path

import polars as pl
import pysam


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--regenie", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    frame = pl.read_csv(args.input, separator="\t")
    fasta = pysam.FastaFile(str(args.fasta))
    indel_keys = frame.filter(pl.col("allele_resolution") == "non_snv").select(
        pl.col("chrom").cast(pl.Int64).alias("CHROM"),
        pl.col("pos").alias("GENPOS"), "representative_A1", "representative_A2")
    regenie = (pl.scan_csv(args.regenie, separator="\t",
                           schema_overrides={"CHROM": pl.Int64, "GENPOS": pl.Int64})
               .select("CHROM", "GENPOS", "ALLELE0", "ALLELE1")
               .join(indel_keys.lazy(), on=["CHROM", "GENPOS"], how="inner").collect())
    regenie = regenie.filter(
        ((pl.col("ALLELE0") == pl.col("representative_A1")) &
         (pl.col("ALLELE1") == pl.col("representative_A2"))) |
        ((pl.col("ALLELE0") == pl.col("representative_A2")) &
         (pl.col("ALLELE1") == pl.col("representative_A1"))))
    matched_indels = regenie.select(
        "CHROM", "GENPOS", "representative_A1", "representative_A2").unique().height
    reference_lookup = {(str(r["CHROM"]), int(r["GENPOS"]), r["representative_A1"], r["representative_A2"]):
                        (r["ALLELE0"], r["ALLELE1"]) for r in regenie.iter_rows(named=True)}
    records, unresolved = [], []
    for row in frame.iter_rows(named=True):
        chrom, pos = str(row["chrom"]), int(row["pos"])
        a1, a2 = row["representative_A1"].upper(), row["representative_A2"].upper()
        if len(a1) == len(a2) == 1:
            base = fasta.fetch("chr" + chrom, pos - 1, pos).upper()
            assert base in (a1, a2)
            ref, alt, source = base, a2 if base == a1 else a1, "hg38_fasta_snv"
        else:
            lookup = reference_lookup.get((chrom, pos, a1, a2))
            if lookup:
                ref, alt = lookup
                ref, alt, source = ref.upper(), alt.upper(), "regenie_allele0_reference"
            else:
                coordinate_id = next((x for x in row["gwfm_ids"].split(";")
                                      if ":" in x), None)
                parts = coordinate_id.rsplit("_", 2)[-2:] if coordinate_id else []
                if len(parts) == 2 and set(map(str.upper, parts)) == {a1, a2}:
                    ref, alt = map(str.upper, parts)
                    source = "gwfm_coordinate_id_ref_alt"
                else:
                    unresolved.append(row)
                    continue
            observed = fasta.fetch("chr" + chrom, pos - 1, pos - 1 + len(ref)).upper()
            if observed != ref:
                unresolved.append({**row, "unresolved_reason": "hg38_reference_mismatch",
                                   "proposed_ref": ref, "observed_hg38": observed})
                continue
        records.append({**row, "ref": ref, "alt": alt, "ref_alt_source": source})
    output = pl.DataFrame(records)
    assert output.height + len(unresolved) == frame.height == 47781
    assert output.select(["chrom", "pos", "ref", "alt"]).unique().height == output.height
    args.output.parent.mkdir(parents=True, exist_ok=True)
    output.write_parquet(args.output, compression="zstd")
    pl.DataFrame(unresolved).write_csv(args.output.with_suffix(".unresolved.tsv"), separator="\t")
    print(json.dumps({"variants": output.height,
                      "snvs": output.filter(pl.col("ref").str.len_chars() == pl.col("alt").str.len_chars()).height,
                      "indels": output.filter(pl.col("ref").str.len_chars() != pl.col("alt").str.len_chars()).height,
                      "unresolved": len(unresolved),
                      "sources": output.group_by("ref_alt_source").len().to_dicts()}))


if __name__ == "__main__":
    main()
