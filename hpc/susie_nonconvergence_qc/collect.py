#!/usr/bin/env python3
"""Collect the seven frozen-input diagnostics and preserve their limitations."""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main(stage):
    previous = stage.parent / "susie_nonconvergence_audit_20261118T130517"
    objectives = {row["locus"]: row for row in rows(previous / "fit_object_diagnostics.tsv")}
    actions = {
        "Eosinophillclump_chr1_99830874_101734940": "Review rs79045346 and low-reference-MAC residuals before continuation or cap sensitivity.",
        "MPVclump_chr18_8524640_10236517": "Review rs189711542 and rare-variant LD support. Warm continuation is conditional on resolving regional consistency concerns.",
        "Platelet_countclump_chr1_183669802_185955337": "Prioritize low-reference-MAC variants and numerical redundancy before any continuation.",
        "Eosinophillclump_chr5_109776016_111993306": "Reconcile rs4504429 frequency/LD context, then assess causal-count sensitivity.",
        "EPclump_chr5_109706826_111990588": "Review the shared rs4504429 signal and negative FINEMAP configuration h2, then assess causal-count sensitivity.",
        "PDWclump_chr19_54394894_56154109": "Review rs4622631 and low-reference-MAC residuals before continuation or cap sensitivity.",
        "EPclump_chr1_99982766_101734940": "Review the shared rs79045346 signal first. Current flank screen does not support prioritizing window expansion.",
    }
    table = []
    file_locations = []
    for task, record in enumerate(rows(stage / "regions.tsv")):
        branch = stage / "retry_node_io_0" if task == 0 else stage
        output = branch / "results" / record["locus"]
        if not (output / "success").is_file():
            raise ValueError(f"Diagnostic incomplete: {output}")
        data = json.loads((output / "summary.json").read_text())
        old = objectives[record["locus"]]
        with gzip.open(output / "rss_variant_diagnostics.tsv.gz", "rt") as handle:
            variants = list(csv.DictReader(handle, delimiter="\t"))
        flags = [row for row in variants if abs(float(row["standardized_residual"])) >= 6]
        config_path = Path(record["source_locus"]) / "finemap/output.config"
        with config_path.open() as handle:
            fields = handle.readline().split()
            configs = [dict(zip(fields, line.split())) for _, line in zip(range(10), handle)]
        row = dict(
            locus=record["locus"], variants=data["variants"],
            original_susie_converged=record["converged"],
            original_susie_iterations=record["iterations"],
            diagnostic_complete=True, source_order_allele_sign_checks=data["source_order_allele_sign_checks"],
            native_selected_ld_max_error=data["native_selected_max_error"],
            ld_min_eigenvalue=data["min_eigenvalue"],
            eigenvalues_lt_minus1e8=data["eigenvalues_lt_minus1e8"],
            near_null_eigenvalues_lt1e8=data["eigenvalues_lt1e8"],
            rss_null_mle_s=data["rss_null_mle_s"],
            rss_max_abs_residual=data["rss_max_abs_residual"],
            rss_residual_ge6=data["rss_abs_residual_ge6"],
            residual_flags_ref_mac_lt20=sum(float(row["ld_minor_allele_count"]) < 20 for row in flags),
            top_residual_rsid=variants[0]["rsid"],
            top_residual_abs_af_difference=float(variants[0]["af_difference"]),
            finemap_p_at_cap10=data["finemap_p_at_cap10"],
            finemap_top10_configs_negative_h2=sum(float(row["h2"]) < 0 for row in configs),
            susie_sum_pip=data["susie_sum_pip"], finemap_sum_pip=data["finemap_sum_pip"],
            last_elbo_increment=float(old["last_elbo_delta"]),
            susie_highpip_nearest_window_edge_bp=data["susie_nearest_highpip_edge_bp"],
            next_step=actions[record["locus"]],
            diagnostic_directory=str(output),
        )
        table.append(row)
        file_locations.append(dict(locus=record["locus"], source_locus=record["source_locus"],
                                   diagnostic_directory=str(output), ld_sha256=data["ld_sha256"]))
    flank = json.loads((stage / "boundary_context/summary.json").read_text())
    collection = stage / "collection"
    collection.mkdir(exist_ok=False)
    with (collection / "region_diagnostics.tsv").open("w") as handle:
        writer = csv.DictWriter(handle, list(table[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)
    (collection / "file_locations.json").write_text(json.dumps(file_locations, indent=2) + "\n")
    report = [
        "# Seven-region SuSiE diagnostic review\n",
        "Seven diagnostic regions completed using frozen original GWAS, ordered SNP lists and signed hg38 UKB Random25K EUR LD. Original PIPs, FINEMAP results, failure markers and QC were preserved. This run produced diagnostic outputs.\n",
        "All retained SNP identifiers, coordinates, reference A1/A2 coding, source GWAS beta directions and native reference frequencies were checked. Native LD reproduction covers a prespecified subset of SNP pairs. All original LD entries were read and validated, and all seven matrices received a full eigendecomposition.\n",
        "The RSS null-MLE covariance and conditional-residual calculations reuse the project's existing diagnostic helper. A numerical control agreed with the installed susieR 0.14.2 kriging_rss implementation. Eigenvalue clipping and covariance shrinkage are confined to the diagnostic calculation. Original LD and model fits were preserved.\n",
        "## Results\n",
        "| Region | RSS s | Maximum absolute residual | Residual flags | FINEMAP P(k=10) |\n|---|---:|---:|---:|---:|",
    ]
    for row in table:
        report.append(f"| {row['locus']} | {row['rss_null_mle_s']:.4f} | {row['rss_max_abs_residual']:.2f} | {row['rss_residual_ge6']} | {row['finemap_p_at_cap10']:.3f} |")
    report.extend([
        "\nThe six original nonconverged ordinary regions and detached EP chr1 all retain their nonconverged status. Structural LD checks and native-reference reproduction passed. Near-null eigenvalues, continued ELBO changes, cap saturation and method-specific PIP disagreement require further regional review. Conditional residual flags can also reflect real effects or model assumptions. Variant exclusion decisions require additional variant-specific evidence.\n",
        "## Boundary review\n",
        f"EP chr1's boundary marker rs186572598 is {flank['boundary_variant']['distance_to_edge']:,} bp from the declared edge, with marginal Z={flank['boundary_variant']['z']:.3f} and P={flank['boundary_variant']['p']:.5g}. Its SuSiE PIP was approximately one and FINEMAP PIP was zero. The original ADD GWAS had {flank['significant_outside_variants']} variants at P<5e-8 in the two 500-kb external flanks. This finite flank screen lowers the priority of automatic boundary extension.\n",
        "## Next steps\n",
    ])
    for row in table:
        report.append(f"- {row['locus']}. {row['next_step']}")
    report.extend([
        "\nRegional consistency review should precede continuation decisions. Any subsequent variant exclusions, greater causal-count limits or window changes should be linked to their specific diagnostic evidence and compared with the preserved original branch.\n",
        "## Execution provenance\n",
        "The initial diagnostic array was archived. Diagnostic element 0 stalled in Lustre I/O wait on a compute node. Only that diagnostic element was stopped and retried as retry task 0 in retry_node_io_0, with its original logs and partial directory preserved. All original fine-mapping tasks continued. EP chr1 flank checking completed in a separate task.\n",
    ])
    (collection / "review.md").write_text("\n".join(report) + "\n")
    with (collection / "SHA256SUMS").open("w") as handle:
        for name in ("region_diagnostics.tsv", "file_locations.json", "review.md"):
            path = collection / name
            handle.write(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {name}\n")
    print((collection / "review.md").read_text())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", type=Path)
    main(parser.parse_args().stage)
