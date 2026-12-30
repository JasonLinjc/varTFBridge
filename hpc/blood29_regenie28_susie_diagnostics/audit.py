#!/usr/bin/env python3
"""Audit an existing PLINK LD matrix and its fine-mapping summary statistics."""

import argparse
import csv
import json
import re
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar


def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_ld(path, n):
    matrix = np.empty((n, n), dtype=np.float64, order="F")
    with path.open("rb") as handle:
        for index, line in enumerate(handle):
            if index >= n:
                raise ValueError("LD has more rows than the SNP list")
            row = np.fromstring(line, dtype=np.float64, sep=" ")
            if row.size != n or not np.isfinite(row).all():
                raise ValueError(f"Invalid LD row {index + 1}")
            matrix[index] = row
    if index + 1 != n:
        raise ValueError("LD has fewer rows than the SNP list")
    return matrix


def max_asymmetry(matrix):
    n = matrix.shape[0]
    return max(float(np.max(np.abs(matrix[i:i+256] - matrix.T[i:i+256])))
               for i in range(0, n, 256))


def read_reference(bim, freq, wanted):
    coordinates = {}
    with bim.open() as handle:
        for line in handle:
            chrom, snp, _, position, a1, a2 = line.split()
            if snp in wanted:
                if snp in coordinates:
                    raise ValueError(f"Duplicate BIM SNP {snp}")
                coordinates[snp] = (chrom, position, a1, a2)
    frequencies = {}
    with freq.open() as handle:
        if handle.readline().split() != ["CHR", "SNP", "A1", "A2", "MAF", "NCHROBS"]:
            raise ValueError("Unexpected PLINK frequency header")
        for line in handle:
            _, snp, a1, a2, maf, nchrobs = line.split()
            if snp in wanted:
                frequencies[snp] = (a1, a2, float(maf), int(nchrobs))
    return coordinates, frequencies


def rss_diagnostics(z, n, values, vectors):
    # SuSiE-RSS null-MLE covariance and sample-size-adjusted Z. The clipping
    # below is used only by this diagnostic, as in susieR 0.14.2.
    adjusted = z * np.sqrt((n - 1) / (z*z + n - 2))
    rotated = vectors.T @ adjusted
    spectrum = np.where(values >= 1e-8, values, 0)

    def likelihood(s):
        variance = (1 - s) * spectrum + s
        return float(np.sum(np.log(variance) + rotated**2 / variance))

    result = minimize_scalar(likelihood, bounds=(1e-8, 1), method="bounded",
                             options={"xatol": 1e-10})
    if not result.success:
        raise ValueError(f"RSS null-MLE failed: {result.message}")
    inverse = 1 / ((1 - result.x) * spectrum + result.x)
    precision_z = vectors @ (inverse * rotated)
    precision_diagonal = np.concatenate(
        [(vectors[i:i+256]**2) @ inverse for i in range(0, len(z), 256)]
    )
    prediction = adjusted - precision_z / precision_diagonal
    residual = precision_z / np.sqrt(precision_diagonal)
    return result.x, adjusted, prediction, residual


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("locus", "bim", "freq", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    d = args.locus
    rows = read_tsv(d / "summary.tsv")
    snps = [row["rsid"] for row in rows]
    order = (d / "ld.snplist").read_text().splitlines()
    p = len(order)
    if snps != order or p != len(set(order)):
        raise ValueError("LD and GWAS IDs differ in order or are duplicated")
    z = np.array([float(row["z"]) for row in rows])
    beta = np.array([float(row["beta"]) for row in rows])
    se = np.array([float(row["se"]) for row in rows])
    n = np.array([float(row["n"]) for row in rows])
    if not (np.isfinite([z, beta, se, n]).all() and (se > 0).all() and (n > 1).all()):
        raise ValueError("Invalid GWAS summary statistics")

    bim, frequency = read_reference(args.bim, args.freq, set(snps))
    aligned = []
    ref_af = np.full(p, np.nan)
    ref_n = np.zeros(p, dtype=int)
    af = np.array([float(row["effect_allele_frequency"]) for row in rows])
    for i, row in enumerate(rows):
        snp = row["rsid"]
        alleles = (row["allele1"], row["allele2"])
        aligned.append(bim.get(snp) == (row["chromosome"], row["position"], *alleles))
        if snp in frequency:
            a1, a2, maf, nchrobs = frequency[snp]
            if (a1, a2) == alleles:
                ref_af[i] = maf
            elif (a2, a1) == alleles:
                ref_af[i] = 1 - maf
            ref_n[i] = nchrobs
    af_diff = np.abs(af - ref_af)

    matrix = read_ld(d / "ld.ld", p)
    metrics = dict(locus=d.name, n_snps=p, gwas_n=float(np.median(n)),
                   gwas_n_min=float(min(n)), gwas_n_max=float(max(n)),
                   z_beta_se_max_error=float(np.max(np.abs(z-beta/se))),
                   bim_mismatches=int(p-sum(aligned)),
                   af_unavailable=int(np.sum(~np.isfinite(af_diff))),
                   af_delta_median=float(np.nanmedian(af_diff)),
                   af_delta_max=float(np.nanmax(af_diff)),
                   af_delta_gt_0_05=int(np.sum(af_diff > 0.05)),
                   af_delta_gt_0_10=int(np.sum(af_diff > 0.10)),
                   ld_diagonal_max_error=float(np.max(np.abs(matrix.diagonal()-1))),
                   ld_asymmetry_max=max_asymmetry(matrix),
                   ld_abs_max=float(np.max(np.abs(matrix))))
    print("Input and matrix checks", json.dumps(metrics), flush=True)

    # Match SuSiE's symmetrization and unit diagonal only for diagnostics.
    matrix = (matrix + matrix.T) * 0.5
    np.fill_diagonal(matrix, 1.0)
    values, vectors = eigh(matrix, check_finite=False, overwrite_a=True, driver="evd")
    metrics.update(ld_eigen_min=float(values[0]), ld_eigen_max=float(values[-1]),
                   ld_eigen_below_m1e8=int(np.sum(values < -1e-8)),
                   ld_eigen_below_m1e3=int(np.sum(values < -1e-3)),
                   ld_eigen_below_m1e2=int(np.sum(values < -1e-2)))
    s, adjusted, predicted, residual = rss_diagnostics(z, metrics["gwas_n"], values, vectors)
    flip = (np.sign(adjusted) != np.sign(predicted)) & (np.abs(z) >= 4) & (np.abs(residual) >= 6)
    lead = int(np.argmax(np.abs(z)))
    metrics.update(rss_s=float(s), rss_max_abs_std_residual=float(np.max(np.abs(residual))),
                   rss_abs_std_residual_ge6=int(np.sum(np.abs(residual) >= 6)),
                   rss_strong_opposite_sign=int(np.sum(flip)), lead_rsid=snps[lead],
                   lead_z=float(z[lead]), lead_af_delta=float(af_diff[lead]),
                   lead_rss_std_residual=float(residual[lead]))
    log = (d / "finemap/output.log_sss").read_text().split("Post-Pr(# of causal SNPs is k)")[-1]
    cap = re.search(r"^\s+10 ->\s+(\S+)", log, re.MULTILINE)
    if cap:
        metrics["finemap_p_at_cap_10"] = float(cap.group(1))

    args.output.mkdir(parents=True, exist_ok=False)
    with (args.output / "variant_qc.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["rsid", "pos", "z", "adjusted_z", "predicted_adjusted_z",
                         "standardized_residual", "bim_match", "gwas_eaf", "reference_eaf",
                         "abs_af_delta", "ref_nchrobs", "rss_opposite_sign_review"])
        for i in np.argsort(-np.abs(residual), kind="stable"):
            writer.writerow([snps[i], rows[i]["position"], z[i], adjusted[i], predicted[i],
                             residual[i], int(aligned[i]), af[i], ref_af[i], af_diff[i],
                             ref_n[i], int(flip[i])])
    (args.output / "summary.json").write_text(json.dumps(metrics, indent=2, allow_nan=False) + "\n")
    print(json.dumps(metrics), flush=True)


if __name__ == "__main__":
    main()
