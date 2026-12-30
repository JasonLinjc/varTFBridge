#!/usr/bin/env python3
"""Screen EP chr1's original window edges using measured GWAS and native LD."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def main(stage):
    manifest = pd.read_csv(stage / "regions.tsv", sep="\t")
    record = manifest.loc[manifest.locus.eq("EPclump_chr1_99982766_101734940")].iloc[0]
    source = Path(record.source_locus)
    output = stage / "boundary_context"
    output.mkdir(exist_ok=False)
    summary = pd.read_csv(source / "summary.tsv", sep="\t")
    target = summary.set_index("rsid").loc["rs186572598"]
    start, end = int(record.start), int(record.end)
    source_gwas = source.parents[1] / "raw/chr1.tsv"
    columns = ["CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "BETA", "SE", "N", "TEST", "p_regenie"]
    regions = []
    for frame in pd.read_csv(source_gwas, sep="\t", usecols=columns, chunksize=200000):
        selected = frame.GENPOS.between(start - 500000, end + 500000) & frame.TEST.eq("ADD")
        regions.append(frame.loc[selected])
    gwas = pd.concat(regions, ignore_index=True)
    outside = gwas.loc[~gwas.GENPOS.between(start, end) & gwas.p_regenie.lt(5e-8)].copy()
    outside["z"] = outside.BETA / outside.SE
    outside["abs_z"] = outside.z.abs()
    outside = outside.sort_values("abs_z", ascending=False, kind="stable")
    all_outside = len(outside)
    selected = outside.head(200).copy()
    key = lambda p, a, b: (int(p), *sorted([a, b]))
    requested = {key(row.GENPOS, row.ALLELE0, row.ALLELE1) for row in selected.itertuples()}
    requested.add(key(target.position, target.allele1, target.allele2))
    offsets = {}
    reference = Path(record.reference_prefix)
    with reference.with_suffix(".bim").open() as f:
        for index, line in enumerate(f):
            chrom, rsid, _, position, a1, a2 = line.split()
            k = key(position, a1, a2)
            if k in requested:
                offsets.setdefault(k, []).append((index, rsid, a1, a2))
    with reference.with_suffix(".fam").open() as f:
        n = sum(1 for _ in f)
    if n != 24986:
        raise ValueError("Unexpected reference size")
    width = (n + 3) // 4
    genotypes = {}
    reference_ids = {}
    with reference.with_suffix(".bed").open("rb") as f:
        if f.read(3) != b"\x6c\x1b\x01":
            raise ValueError("Unexpected PLINK BED representation")
        for k, matches in offsets.items():
            if len(matches) != 1:
                continue
            index, rsid, a1, a2 = matches[0]
            f.seek(3 + index * width)
            packed = np.frombuffer(f.read(width), dtype=np.uint8)
            codes = ((packed[:, None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3).ravel()[:n]
            dosage = np.array([2., np.nan, 1., 0.])[codes]
            dosage -= np.nanmean(dosage)
            dosage[np.isnan(dosage)] = 0
            norm = np.linalg.norm(dosage)
            if norm > 0:
                genotypes[k] = dosage / norm
                reference_ids[k] = rsid
    target_key = key(target.position, target.allele1, target.allele2)
    if target_key not in genotypes:
        raise ValueError("Boundary variant unavailable in reference")
    correlations = []
    for row in selected.itertuples():
        k = key(row.GENPOS, row.ALLELE0, row.ALLELE1)
        correlation = float(genotypes[target_key] @ genotypes[k]) if k in genotypes else np.nan
        correlations.append(correlation)
    selected["reference_rsid"] = [reference_ids.get(key(row.GENPOS, row.ALLELE0, row.ALLELE1), "") for row in selected.itertuples()]
    selected["ld_r2_to_boundary_snp"] = np.square(correlations)
    selected.to_csv(output / "outside_signals.tsv", sep="\t", index=False)
    target_details = dict(rsid="rs186572598", position=int(target.position), z=float(target.z),
                          p=float(target.p), distance_to_edge=int(end-target.position))
    result = dict(locus=record.locus, original_window=[start, end], flanking_screen_bp=500000,
                  boundary_variant=target_details, significant_outside_variants=all_outside,
                  strongest_outside_variants_screened=len(selected),
                  native_LD_available=int(selected.ld_r2_to_boundary_snp.notna().sum()),
                  max_outside_r2=float(selected.ld_r2_to_boundary_snp.max()) if selected.ld_r2_to_boundary_snp.notna().any() else None,
                  high_LD_r2_ge08=int(selected.ld_r2_to_boundary_snp.ge(.8).sum()),
                  scope="Original raw GWAS within 500 kb on each side; native LD to at most 200 strongest outside signals. No regional model was extended or refitted.")
    (output / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", type=Path)
    main(parser.parse_args().stage)
