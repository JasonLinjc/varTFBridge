#!/usr/bin/env python3
"""Resolve held GWFM variants from a saved Open Targets search response."""

import argparse
import json
from pathlib import Path

import polars as pl
import pysam


def parse_variant_id(identifier):
    parts = identifier.split("_", 3)
    if len(parts) != 4:
        return None
    chrom, position, ref, alt = parts
    try:
        position = int(position)
    except ValueError:
        return None
    return chrom, position, ref.upper(), alt.upper()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--response", type=Path, required=True)
    parser.add_argument("--variables", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    frame = pl.read_csv(args.input, separator="\t")
    response = json.loads(args.response.read_text())["data"]
    variables = json.loads(args.variables.read_text())
    by_rsid = {variables[alias]: result for alias, result in response.items()}
    fasta = pysam.FastaFile(str(args.fasta))
    resolved, audit = [], []
    for row in frame.iter_rows(named=True):
        rsids = [identifier for identifier in row["gwfm_ids"].split(";")
                 if identifier.startswith("rs")]
        hits = []
        for rsid in rsids:
            hits.extend(by_rsid.get(rsid, {}).get("hits", []))
        parsed = [parsed for hit in hits
                  if (parsed := parse_variant_id(hit["id"])) is not None]
        chrom, position = str(row["chrom"]), int(row["pos"])
        allele1 = row["representative_A1"].upper()
        allele2 = row["representative_A2"].upper()
        exact = [item for item in parsed
                 if item[0] == chrom and item[1] == position
                 and {item[2], item[3]} == {allele1, allele2}]
        exact = sorted(set(exact))
        valid = []
        for item in exact:
            ref = item[2]
            observed = fasta.fetch(f"chr{chrom}", position - 1,
                                   position - 1 + len(ref)).upper()
            if observed == ref:
                valid.append(item)
        orientations = {(item[2], item[3]) for item in valid}
        if len(orientations) == 1:
            ref, alt = next(iter(orientations))
            status = "resolved"
            resolved.append({
                **row,
                "ref": ref,
                "alt": alt,
                "ref_alt_source": "opentargets_grch38_exact_variant_id",
                "opentargets_variant_id": f"{chrom}_{position}_{ref}_{alt}",
            })
        elif not hits:
            status = "not_returned"
        elif not exact:
            status = "allele_or_coordinate_mismatch"
        elif not valid:
            status = "hg38_reference_mismatch"
        else:
            status = "ambiguous_exact_records"
        audit.append({
            **row,
            "opentargets_status": status,
            "opentargets_hits": json.dumps([hit["id"] for hit in hits]),
        })

    args.output.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame(resolved).write_parquet(args.output, compression="zstd")
    pl.DataFrame(audit).write_csv(args.output.with_suffix(".audit.tsv"), separator="\t")
    summary = (pl.DataFrame(audit).group_by("opentargets_status").len()
               .sort("opentargets_status").to_dicts())
    print(json.dumps({"resolved": len(resolved), "audit": len(audit),
                      "status": summary}))


if __name__ == "__main__":
    main()
