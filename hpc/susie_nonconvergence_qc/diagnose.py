#!/usr/bin/env python3
"""Diagnose frozen SuSiE regions without changing inputs or fitting a model."""

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import eigh

from rss_helpers import max_asymmetry, rss_diagnostics


def save(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def fingerprint(path):
    stat = path.stat()
    return [stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns]


def check_native_reference(summary, locus, selected, reference, output):
    """Verify every retained SNP and reproduce a preselected LD submatrix."""
    wanted = set(summary.rsid)
    offsets = {}
    with reference.with_suffix(".bim").open() as handle:
        for index, line in enumerate(handle):
            chrom, rsid, _, position, a1, a2 = line.split()
            if rsid in wanted:
                if rsid in offsets:
                    raise ValueError(f"Duplicate reference identifier {rsid}")
                offsets[rsid] = (index, chrom, int(position), a1, a2)
    if set(offsets) != wanted:
        raise ValueError("Reference BIM does not contain the exact SNP set")
    with reference.with_suffix(".fam").open() as handle:
        reference_n = sum(1 for _ in handle)
    if reference_n != 24986:
        raise ValueError(f"Unexpected LD reference size {reference_n}")
    width = (reference_n + 3) // 4
    native = np.empty((len(selected), reference_n), dtype=np.float64)
    selected_rows = {int(index): j for j, index in enumerate(selected)}
    shift = np.array([0, 2, 4, 6], dtype=np.uint8)
    records = []
    with reference.with_suffix(".bed").open("rb") as handle:
        if handle.read(3) != b"\x6c\x1b\x01":
            raise ValueError("Expected a variant-major PLINK BED")
        for index, row in enumerate(summary.itertuples(index=False)):
            offset, chrom, position, a1, a2 = offsets[row.rsid]
            if (chrom, position, a1, a2) != (
                str(row.chromosome), int(row.position), row.allele1, row.allele2
            ):
                raise ValueError(f"Reference coordinate or A1/A2 mismatch {row.rsid}")
            handle.seek(3 + offset * width)
            packed = np.frombuffer(handle.read(width), dtype=np.uint8)
            codes = ((packed[:, None] >> shift) & 3).ravel()[:reference_n]
            counts = np.bincount(codes, minlength=4)
            called = reference_n - int(counts[1])
            allele_count = int(2 * counts[0] + counts[2])
            frequency = allele_count / (2 * called)
            missing = int(counts[1]) / reference_n
            records.append(dict(
                rsid=row.rsid, reference_a1_frequency=frequency,
                missing_rate=missing, reference_mac=min(allele_count, 2 * called - allele_count),
                gwas_a1_frequency=float(row.effect_allele_frequency),
                frequency_difference=abs(row.effect_allele_frequency - frequency),
            ))
            if index in selected_rows:
                dosage = np.array([2.0, np.nan, 1.0, 0.0])[codes]
                dosage -= 2 * frequency
                dosage[np.isnan(dosage)] = 0
                norm = np.linalg.norm(dosage)
                if norm <= 0:
                    raise ValueError(f"Monomorphic retained variant {row.rsid}")
                native[selected_rows[index]] = dosage / norm
    frame = pd.DataFrame(records)
    cached = pd.read_csv(locus / "ld.variant_qc.tsv", sep="\t").set_index("rsid")
    cached = cached.loc[summary.rsid]
    if not np.allclose(frame.reference_a1_frequency, cached.ld_a1_frequency, rtol=0, atol=1e-12):
        raise ValueError("Reference allele frequencies differ from original LD QC")
    if not np.allclose(frame.missing_rate, cached.missing_rate, rtol=0, atol=1e-12):
        raise ValueError("Reference missingness differs from original LD QC")
    frame.to_csv(output / "native_reference_qc.tsv.gz", sep="\t", index=False)
    return native @ native.T, frame


def diagnose(stage, task):
    manifest = pd.read_csv(stage / "regions.tsv", sep="\t")
    record = manifest.iloc[task]
    locus = Path(record.source_locus)
    output = stage / "results" / str(record.locus)
    output.mkdir(parents=True, exist_ok=False)
    summary = pd.read_csv(locus / "summary.tsv", sep="\t", dtype={"chromosome": str})
    ids = summary.rsid.tolist()
    if ids != (locus / "ld.snplist").read_text().splitlines() or not summary.rsid.is_unique:
        raise ValueError("Summary and LD SNP order differs or is duplicated")
    finemap = pd.read_csv(locus / "finemap/input.z", sep=r"\s+", dtype={"chromosome": str})
    identity = ["rsid", "chromosome", "position", "allele1", "allele2"]
    if not summary[identity].equals(finemap[identity]):
        raise ValueError("FINEMAP coordinates, SNPs or effect-allele order differ")
    for name in ("beta", "se", "maf"):
        if not np.allclose(summary[name], finemap[name], rtol=1e-10, atol=1e-12):
            raise ValueError(f"FINEMAP input differs for {name}")
    z = summary.z.to_numpy()
    if not np.isfinite(summary[["z", "beta", "se", "n"]]).all().all():
        raise ValueError("Nonfinite GWAS input")
    if not (summary.se.gt(0).all() and summary.n.gt(1).all()):
        raise ValueError("Invalid GWAS standard errors or sample sizes")
    if not np.allclose(z, summary.beta / summary.se, rtol=1e-10, atol=1e-12):
        raise ValueError("GWAS Z and beta/SE differ")
    same = summary.allele1.eq(summary.source_allele1) & summary.allele2.eq(summary.source_allele0)
    swapped = summary.allele1.eq(summary.source_allele0) & summary.allele2.eq(summary.source_allele1)
    if not (same | swapped).all():
        raise ValueError("Unresolved GWAS source allele orientation")
    if not np.allclose(summary.beta, np.where(same, summary.source_beta, -summary.source_beta), rtol=1e-10, atol=1e-12):
        raise ValueError("GWAS beta sign differs from documented source allele orientation")
    ld = locus / "ld.ld"
    initial_fingerprint = fingerprint(ld)
    if initial_fingerprint != json.loads(record.ld_fingerprint):
        raise ValueError("LD file identity changed since diagnostic preparation")

    susie = pd.read_csv(locus / "susie/pip.tsv", sep="\t").set_index("rsid").loc[ids]
    fm = pd.read_csv(locus / "finemap/output.snp", sep=r"\s+").set_index("rsid").loc[ids]
    rng = np.random.default_rng(20261118)
    chosen = set(np.argsort(-np.abs(z), kind="stable")[:50])
    chosen.update(np.flatnonzero((susie.pip.to_numpy() >= 0.1) | (fm.prob.to_numpy() >= 0.1)))
    for mask in (summary.ld_minor_allele_count.lt(20), summary.maf.lt(.01), summary.maf.ge(.01)):
        pool = np.flatnonzero(mask)
        chosen.update(rng.choice(pool, min(32, len(pool)), replace=False))
    selected = np.array(sorted(chosen), dtype=int)
    chrom = str(summary.chromosome.iloc[0])
    reference = Path(record.reference_prefix)
    for suffix in (".bed", ".bim", ".fam"):
        if fingerprint(reference.with_suffix(suffix)) != json.loads(record[f"reference{suffix}_fingerprint"]):
            raise ValueError(f"Reference file changed {suffix}")
    native, frequency = check_native_reference(summary, locus, selected, reference, output)
    print(f"{record.locus}: verified all {len(ids)} reference genotypes, allele frequencies and source directions", flush=True)

    p = len(ids)
    matrix = np.empty((p, p), order="F", dtype=np.float64)
    digest = hashlib.sha256()
    nrows = 0
    with ld.open("rb") as handle:
        for index, line in enumerate(handle):
            digest.update(line)
            values = np.fromstring(line.decode("ascii"), sep=" ")
            if index >= p or len(values) != p or not np.isfinite(values).all():
                raise ValueError(f"Invalid LD dimensions or values at row {index}")
            matrix[index] = values
            nrows += 1
    if nrows != p or fingerprint(ld) != initial_fingerprint:
        raise ValueError("LD row count or file identity changed")
    native_error = float(np.max(np.abs(matrix[np.ix_(selected, selected)] - native)))
    metrics = dict(
        locus=record.locus, variants=p, gwas_n=float(summary.n.median()),
        ld_sha256=digest.hexdigest(), source_ld_fingerprint=initial_fingerprint,
        ld_reference_n=24986, source_order_allele_sign_checks=True,
        ld_diag_error=float(np.max(np.abs(matrix.diagonal() - 1))),
        ld_asymmetry=max_asymmetry(matrix), ld_max_abs_r=float(np.max(np.abs(matrix))),
        native_selected_variants=len(selected), native_selected_max_error=native_error,
        native_check_scope="all SNP frequencies and alleles; selected signed LD submatrix",
        af_difference_max=float(frequency.frequency_difference.max()),
        af_difference_gt_005=int(frequency.frequency_difference.gt(.05).sum()),
        reference_mac_lt20=int(frequency.reference_mac.lt(20).sum()),
        ld_file_modified=False,
    )
    save(output / "representation.json", metrics)
    if native_error > 1e-8 or metrics["ld_diag_error"] > 1e-8 or metrics["ld_asymmetry"] > 1e-8:
        raise ValueError("Native LD or matrix representation requires investigation")

    region_start, region_end = int(record.start), int(record.end)
    edge_distance = np.minimum(summary.position - region_start, region_end - summary.position)
    boundary = summary[identity + ["z", "p", "maf", "ld_minor_allele_count"]].copy()
    boundary["susie_pip"] = susie.pip.to_numpy()
    boundary["finemap_pip"] = fm.prob.to_numpy()
    boundary["distance_to_declared_window_edge"] = edge_distance
    boundary["distance_to_retained_snp_edge"] = np.minimum(summary.position-summary.position.min(), summary.position.max()-summary.position)
    boundary.loc[(boundary.susie_pip >= .1) | (boundary.finemap_pip >= .1) | (boundary.p < 5e-8)].to_csv(output / "signals_and_boundaries.tsv", sep="\t", index=False)
    for method, pip in (("susie", susie.pip.to_numpy()), ("finemap", fm.prob.to_numpy())):
        high = pip >= .1
        metrics[f"{method}_pip01_near100kb_declared_edge"] = int(np.sum(high & (edge_distance <= 100000)))
        metrics[f"{method}_nearest_highpip_edge_bp"] = int(edge_distance[high].min()) if high.any() else None
    log = (locus / "finemap/output.log_sss").read_text()
    posterior = {int(k): float(v) for k, v in re.findall(r"^\s+(\d+) -> ([0-9.eE+\-]+)\s*$", log.split("- Post-Pr(# of causal SNPs is k)   :")[-1], re.M)}
    metrics["finemap_p_at_cap10"] = posterior.get(10)
    metrics["finemap_sum_pip"] = float(fm.prob.sum())
    metrics["susie_sum_pip"] = float(susie.pip.sum())
    save(output / "pre_spectral.json", metrics)
    print(f"{record.locus}: full LD checked; beginning full eigendecomposition ({p} SNPs)", flush=True)
    values, vectors = eigh(matrix, overwrite_a=True, check_finite=False, driver="evd")
    del matrix
    metrics.update(
        min_eigenvalue=float(values[0]), max_eigenvalue=float(values[-1]),
        eigenvalues_lt_minus1e8=int(np.sum(values < -1e-8)),
        eigenvalues_lt_minus1e3=int(np.sum(values < -1e-3)),
        eigenvalues_lt1e8=int(np.sum(values < 1e-8)),
    )
    print(f"{record.locus}: full eigendecomposition done, min eigenvalue {values[0]}", flush=True)
    s, adjusted, predicted, residual = rss_diagnostics(z, metrics["gwas_n"], values, vectors)
    variant = summary[identity + ["z", "p", "effect_allele_frequency", "ld_minor_allele_count"]].copy()
    variant["adjusted_z"] = adjusted
    variant["predicted_adjusted_z"] = predicted
    variant["standardized_residual"] = residual
    variant["af_difference"] = frequency.frequency_difference
    variant["susie_pip"] = susie.pip.to_numpy()
    variant["finemap_pip"] = fm.prob.to_numpy()
    variant["abs_residual"] = np.abs(residual)
    variant.sort_values("abs_residual", ascending=False, kind="stable").to_csv(output / "rss_variant_diagnostics.tsv.gz", sep="\t", index=False)
    metrics.update(rss_null_mle_s=float(s), rss_max_abs_residual=float(np.abs(residual).max()),
                   rss_abs_residual_ge6=int(np.sum(np.abs(residual) >= 6)),
                   rss_strong_opposite_sign=int(np.sum((np.sign(adjusted) != np.sign(predicted)) & (np.abs(z) >= 4) & (np.abs(residual) >= 6))))
    metrics["diagnostic_interpretation"] = "Full-spectrum LD and null-MLE RSS consistency screens, with no SNP exclusions or model/LD changes. Residual thresholds are descriptive review flags, not calibrated outlier P values."
    save(output / "summary.json", metrics)
    (output / "success").write_text("Diagnostic complete; scientific interpretation required.\n")
    print(json.dumps(metrics, allow_nan=False), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", type=Path)
    parser.add_argument("task", type=int)
    args = parser.parse_args()
    diagnose(args.stage, args.task)


if __name__ == "__main__":
    main()
