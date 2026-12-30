#!/usr/bin/env python3
"""Verify two chr16 allele frequencies directly from GWAS records and reference BED."""
import argparse
import csv
import subprocess
from pathlib import Path

import numpy as np

from make_ld import decode


TARGETS = {
    "rs12928327": "DRAGEN:chr16:70103151:A:G",
    "rs8057409": "DRAGEN:chr16:70639631:C:G",
}


def matching_lines(path, patterns):
    command = ["grep", "-F"]
    for pattern in patterns:
        command.extend(["-e", pattern])
    result = subprocess.run([*command, str(path)], capture_output=True, text=True)
    if result.returncode not in (0, 1):
        raise RuntimeError(f"{path}: {result.stderr}")
    return result.stdout.splitlines()


def exact_rows(path, key, wanted, require_all=True):
    with path.open() as handle:
        fields = handle.readline().rstrip("\n").split("\t")
    column = fields.index(key)
    matches = {}
    for line in matching_lines(path, [f"\t{x}\t" for x in wanted]):
        cells = line.split("\t")
        identifier = cells[column]
        if identifier in wanted:
            if identifier in matches or len(cells) != len(fields):
                raise ValueError(f"Duplicate or malformed match for {identifier}: {path}")
            matches[identifier] = dict(zip(fields, cells))
    if require_all and matches.keys() != set(wanted):
        raise ValueError(f"Incomplete matches: {path}: {list(matches)}")
    return matches


def oriented(a1, a2, frequency, expected):
    if (a1, a2) == expected:
        return frequency
    if (a2, a1) == expected:
        return 1 - frequency
    raise ValueError(f"Different allele pairs: {(a1, a2)} and {expected}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("bfile", "eigen-info", "source-manifest", "old-summary", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    with args.source_manifest.open() as handle:
        sources = {row["trait"]: Path(row["source_file"])
                   for row in csv.DictReader(handle, delimiter="\t")}
    with args.old_summary.open() as handle:
        summary = {row["rsid"]: row for row in csv.DictReader(handle, delimiter="\t")
                   if row["rsid"] in TARGETS}
    selected = {}
    with args.bfile.with_suffix(".bim").open() as handle:
        for i, line in enumerate(handle):
            chrom, snp, _, pos, a1, a2 = line.split()
            if snp in TARGETS:
                if snp in selected:
                    raise ValueError(f"Duplicate BIM identifier {snp}")
                selected[snp] = (i, chrom, pos, a1, a2)
    if selected.keys() != TARGETS.keys():
        raise ValueError("Missing reference SNP")
    with args.bfile.with_suffix(".fam").open() as handle:
        n = sum(1 for _ in handle)
    if n != 24986:
        raise ValueError("Unexpected UKB 25K reference size")
    width = (n + 3) // 4
    eigen = exact_rows(args.eigen_info, "ID", TARGETS)
    ref = {}
    with args.bfile.with_suffix(".bed").open("rb") as handle:
        if handle.read(3) != b"\x6c\x1b\x01":
            raise ValueError("Expected variant-major BED")
        for snp, (index, chrom, pos, a1, a2) in selected.items():
            if (chrom, pos, a1, a2) != tuple(summary[snp][key] for key in
                                             ("chromosome", "position", "allele1", "allele2")):
                raise ValueError(f"Existing summary differs from BIM: {snp}")
            handle.seek(3 + index * width)
            x = decode(handle.read(width), n)
            er = eigen[snp]
            if (er["Chrom"], er["PhysPos"]) != (chrom, pos):
                raise ValueError(f"GCTB coordinates disagree: {snp}")
            ref[snp] = {
                "hg38": pos, "ld_a1": a1, "ld_a2": a2,
                "ukb25k_a1_freq": float(np.nanmean(x) / 2),
                "ukb25k_n_called": int(np.isfinite(x).sum()),
                "ukb10k_a1_freq": oriented(er["A1"], er["A2"], float(er["A1Freq"]), (a1, a2)),
            }

    rows = []
    for trait in ("maximum_ascending_aortic_diameter",
                  "maximum_descending_aortic_diameter", "body_mass_index"):
        source = sources[trait]
        raw = exact_rows(source, "ID", TARGETS.values(),
                         require_all=trait == "maximum_ascending_aortic_diameter")
        for snp, source_id in TARGETS.items():
            if source_id not in raw:
                print(trait, snp, "absent from comparator", flush=True)
                continue
            row = raw[source_id]
            r = ref[snp]
            if (row["CHROM"].removeprefix("chr"), row["GENPOS"]) != ("16", r["hg38"]):
                raise ValueError(f"Source coordinates disagree: {trait} {snp}")
            freq = oriented(row["ALLELE1"], row["ALLELE0"], float(row["A1FREQ"]),
                            (r["ld_a1"], r["ld_a2"]))
            if trait == "maximum_ascending_aortic_diameter":
                if not np.isclose(freq, float(summary[snp]["effect_allele_frequency"]),
                                  rtol=0, atol=1e-10):
                    raise ValueError(f"Stored GWAS allele frequency differs: {snp}")
            rows.append(dict(trait=trait, rsid=snp, **r, gwas_a1_freq=freq,
                             abs_diff_25k=abs(freq-r["ukb25k_a1_freq"]),
                             gwas_n=row["N"], gwas_info=row["INFO"], gwas_mac=row["MAC"],
                             gwas_beta_original=row["BETA"], gwas_se=row["SE"],
                             source_id=source_id, source=str(source)))
        print(trait, "verified", flush=True)
    with args.output.open("x") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
