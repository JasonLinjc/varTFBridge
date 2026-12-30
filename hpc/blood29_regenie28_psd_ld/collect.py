#!/usr/bin/env python3
"""Compare the original and rebuilt LD diagnostic outputs without refitting."""
import csv
import json
import math
import re
import sys
from pathlib import Path


def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main(root):
    baseline = {row["audit_id"]: row for row in read_tsv(root / "audit_summary.tsv")}
    inputs = read_tsv(root / "loci.tsv")
    if len(inputs) != 7 or set(baseline) != {row["audit_id"] for row in inputs}:
        raise ValueError("Expected seven matching audit entries")
    results = []
    target_results = []
    targets = {"rs12928327", "rs8057409"}

    for row in inputs:
        audit_id = row["audit_id"]
        original = Path(row["locus_dir"])
        rebuilt = root / "loci" / original.name
        before = baseline[audit_id]
        qc = root / "qc" / audit_id
        after = json.loads((qc / "summary.json").read_text())
        g = json.loads((rebuilt / "ld.log").read_text())
        variants = read_tsv(qc / "variant_qc.tsv")
        if not (
            (original / "ld.snplist").read_bytes() == (rebuilt / "ld.snplist").read_bytes()
            and g["n"] == 24986
            and g["variants"] == len(variants) == int(before["n_snps"]) == after["n_snps"]
        ):
            raise ValueError(f"Changed LD reference or SNP ordering: {original.name}")
        if after["ld_eigen_min"] < -1e-8 or not math.isfinite(after["rss_s"]):
            raise ValueError(f"Rebuilt LD diagnostics failed: {original.name}")
        boundaries = re.search(r"_chr\d+_(\d+)_(\d+)$", original.name)
        start, end = map(int, boundaries.groups())

        def edge_distance(position):
            return min(int(position) - start, end - int(position))

        with (original / "finemap/output.snp").open() as handle:
            fields = next(handle).split()
            finemap = [dict(zip(fields, line.split())) for line in handle if line.strip()]
        max_edge_pip = max((float(v["prob"]) for v in finemap
                            if edge_distance(v["position"]) <= 100_000), default=0)
        high_residuals = [v for v in variants if abs(float(v["standardized_residual"])) >= 6]
        results.append(dict(
            **row, region_hg38=original.name, n_snps=after["n_snps"],
            ld_min_eigen_old=before["ld_eigen_min"], ld_min_eigen_new=after["ld_eigen_min"],
            rss_s_old=before["rss_s"], rss_s_new=after["rss_s"],
            max_abs_rss_residual_old=before["rss_max_abs_std_residual"],
            max_abs_rss_residual_new=after["rss_max_abs_std_residual"],
            abs_rss_residual_ge6_old=before["rss_abs_std_residual_ge6"],
            abs_rss_residual_ge6_new=len(high_residuals),
            max_residual_rsid_new=variants[0]["rsid"],
            max_residual_distance_to_edge_bp=edge_distance(variants[0]["pos"]),
            high_residuals_within_100kb_of_edge=sum(edge_distance(v["pos"]) <= 100_000
                                                  for v in high_residuals),
            baseline_finemap_max_pip_within_100kb_of_edge=max_edge_pip,
            baseline_finemap_p_at_k10=after["finemap_p_at_cap_10"],
        ))
        if row["trait"] == "maximum_ascending_aortic_diameter":
            pip = {v["rsid"]: v["prob"] for v in finemap if v["rsid"] in targets}
            target_results = [dict(**v, baseline_finemap_pip=pip[v["rsid"]])
                              for v in variants if v["rsid"] in targets]
    assert len(target_results) == 2
    for filename, rows in (("ld_comparison.tsv", results), ("aorta_variant_qc.tsv", target_results)):
        with (root / filename).open("x") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t",
                                    lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
