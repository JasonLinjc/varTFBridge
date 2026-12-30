#!/usr/bin/env python3
"""Resolve GWFM REF/ALT orientation from downloaded Ensembl variation records.

The script does not contact Ensembl.  It consumes saved responses from the
official ``POST /variation/human`` endpoint and requires a unique biological
edit matching one GRCh38 mapping.  This avoids guessing at multiallelic repeat
loci where both allele strings can match the reference sequence.
"""

import argparse
import json
from pathlib import Path

import polars as pl
import pysam


COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def minimal_edit(position, ref, alt):
    prefix = 0
    while prefix < min(len(ref), len(alt)) and ref[prefix] == alt[prefix]:
        prefix += 1
    ref_core, alt_core = ref[prefix:], alt[prefix:]
    suffix = 0
    while (suffix < min(len(ref_core), len(alt_core)) and
           ref_core[-1 - suffix] == alt_core[-1 - suffix]):
        suffix += 1
    if suffix:
        ref_core, alt_core = ref_core[:-suffix], alt_core[:-suffix]
    start = position + prefix
    return start, start + len(ref_core) - 1, ref_core, alt_core


def apply_edit(fasta, chrom, window_start, window_end, start, end, ref, alt):
    sequence = fasta.fetch(f"chr{chrom}", window_start - 1, window_end).upper()
    left = start - window_start
    right = left if end < start else end - window_start + 1
    if sequence[left:right] != ref:
        return None
    return sequence[:left] + alt + sequence[right:]


def load_responses(paths):
    response = {}
    for path in paths:
        response.update(json.loads(path.read_text()))
    by_alias = {}
    for key, record in response.items():
        for identifier in [key, record.get("name", ""), *record.get("synonyms", [])]:
            if identifier:
                by_alias[identifier] = record
    return response, by_alias


def resolve_row(row, record, fasta):
    chrom = str(row["chrom"])
    position = int(row["pos"])
    allele1 = row["representative_A1"].upper()
    allele2 = row["representative_A2"].upper()
    mappings = [
        mapping for mapping in record.get("mappings", [])
        if mapping.get("assembly_name") == "GRCh38"
        and str(mapping.get("seq_region_name")) == chrom
    ]
    matches = []
    for ref, alt in [(allele1, allele2), (allele2, allele1)]:
        start, end, ref_core, alt_core = minimal_edit(position, ref, alt)
        ref_matches = (
            fasta.fetch(f"chr{chrom}", position - 1,
                        position - 1 + len(ref)).upper() == ref
        )
        if not ref_matches:
            continue
        for mapping in mappings:
            alleles = mapping["allele_string"].split("/")
            if int(mapping.get("strand", 1)) == -1:
                alleles = [
                    "-" if allele == "-" else reverse_complement(allele)
                    for allele in alleles
                ]
            mapped_ref = "" if alleles[0] == "-" else alleles[0]
            mapped_start = int(mapping["start"])
            mapped_end = int(mapping["end"])
            for mapped_alt_string in alleles[1:]:
                mapped_alt = "" if mapped_alt_string == "-" else mapped_alt_string
                window_start = max(1, min(start, mapped_start) - 150)
                window_end = max(end, mapped_end) + 150
                gwfm_sequence = apply_edit(
                    fasta, chrom, window_start, window_end,
                    start, end, ref_core, alt_core)
                ensembl_sequence = apply_edit(
                    fasta, chrom, window_start, window_end,
                    mapped_start, mapped_end, mapped_ref, mapped_alt)
                if (gwfm_sequence is not None and ensembl_sequence is not None
                        and gwfm_sequence == ensembl_sequence):
                    matches.append({
                        "ref": ref,
                        "alt": alt,
                        "mapping_start": mapped_start,
                        "mapping_end": mapped_end,
                        "mapping_ref": mapped_ref or "-",
                        "mapping_alt": mapped_alt or "-",
                    })
    orientations = {(match["ref"], match["alt"]) for match in matches}
    if len(orientations) == 1:
        ref, alt = next(iter(orientations))
        return "resolved", ref, alt, mappings, matches
    status = "no_equivalent_allele" if not orientations else "ambiguous_multiallelic"
    return status, "", "", mappings, matches


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--response", type=Path, action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    frame = pl.read_csv(args.input, separator="\t")
    response, by_alias = load_responses(args.response)
    fasta = pysam.FastaFile(str(args.fasta))
    resolved = []
    audit = []
    for row in frame.iter_rows(named=True):
        rsids = [identifier for identifier in row["gwfm_ids"].split(";")
                 if identifier.startswith("rs")]
        if not rsids:
            audit.append({**row, "ensembl_status": "not_an_rsid",
                          "ensembl_primary": "", "ensembl_matches": "[]"})
            continue
        record = next((by_alias[identifier] for identifier in rsids
                       if identifier in by_alias), None)
        if record is None:
            audit.append({**row, "ensembl_status": "not_returned",
                          "ensembl_primary": "", "ensembl_matches": "[]"})
            continue
        status, ref, alt, mappings, matches = resolve_row(row, record, fasta)
        audit.append({
            **row,
            "ensembl_status": status,
            "ensembl_primary": record.get("name", ""),
            "ensembl_matches": json.dumps(matches, separators=(",", ":")),
        })
        if status == "resolved":
            resolved.append({
                **row,
                "ref": ref,
                "alt": alt,
                "ref_alt_source": "ensembl_grch38_unique_equivalent",
                "ensembl_primary": record.get("name", ""),
            })

    args.output.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame(resolved).write_parquet(args.output, compression="zstd")
    audit_path = args.output.with_suffix(".audit.tsv")
    pl.DataFrame(audit).write_csv(audit_path, separator="\t")
    response_path = args.output.with_suffix(".ensembl_response.json")
    response_path.write_text(json.dumps(response, indent=2, sort_keys=True) + "\n")
    summary = (pl.DataFrame(audit).group_by("ensembl_status").len()
               .sort("ensembl_status").to_dicts())
    print(json.dumps({"resolved": len(resolved), "audit": len(audit),
                      "status": summary, "response_records": len(response)}))


if __name__ == "__main__":
    main()
