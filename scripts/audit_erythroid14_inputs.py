#!/usr/bin/env python3
"""Read-only audit of frozen regional integration and original fit artifacts."""

import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
import sys

from project_foodie_three_cell_finemapping import ERYTHROID_TRAITS


def records(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_table(path, rows):
    with path.open("x") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def nonempty(path):
    return path.is_file() and path.stat().st_size > 0


def audit_trait(base, panel, trait):
    integrated = panel / "traits" / trait
    summary = json.loads((integrated / "summary.json").read_text())
    frozen_qc = {r["locus_id"]: r for r in records(integrated / "locus_qc.tsv")}
    loci = []
    for scope, folder in (
        ("ordinary", "erythroid14_regenie_clump_finemap_hg38_20260919"),
        ("oversized", "erythroid15_oversized_joint_hg38_20260921"),
    ):
        root = base / folder / "traits" / trait
        for row in records(root / "manifests/all_loci.tsv"):
            if scope == "ordinary" and int(row["n_variants_raw"]) > 50000:
                continue  # Recovered oversized inputs have their own manifest below.
            loc = root / "loci" / row["locus_id"]
            snp = loc / "finemap/output.snp"
            marker = (loc / "finemap/success").exists()
            header_valid = False
            if nonempty(snp):
                with snp.open() as handle:
                    header_valid = {"rsid", "prob"} <= set(handle.readline().split())
            diag = loc / "susie/diagnostics.tsv"
            susie = "not_completed_or_discontinued"
            if (loc / "susie/success").exists():
                if nonempty(diag) and nonempty(loc / "susie/pip.tsv"):
                    metrics = {x["metric"]: x["value"] for x in records(diag)}
                    value = metrics.get("converged", "").lower()
                    susie = "converged" if value == "true" else "nonconverged" if value == "false" else "convergence_unknown"
                else:
                    susie = "success_marker_but_outputs_missing"
            q = frozen_qc.get(row["locus_id"], {})
            loci.append(dict(
                trait=trait, scope=scope, locus_id=row["locus_id"],
                source_path=str(loc), manifest_raw_variants=row["n_variants_raw"],
                finemap_success_marker=marker, finemap_nonempty_snp=nonempty(snp),
                finemap_header_valid=header_valid,
                finemap_artifact_complete=marker and nonempty(snp) and header_valid,
                susie_status=susie, integrated_locus_present=bool(q),
                integrated_variants=q.get("variants", ""),
                finemap_pip_sum=q.get("finemap_pip_sum", ""),
                kmax10_saturation_screen=q.get("kmax10_saturation_screen", ""),
                scientific_qc=q.get("scientific_qc", "unknown"),
            ))
    expected_ids = {r["locus_id"] for r in loci}
    assert len(expected_ids) == len(loci), (trait, "duplicate manifest locus")
    assert expected_ids == set(frozen_qc), (trait, "manifest/integration locus mismatch")
    assert len(loci) == summary["loci"]
    assert sum(int(r["integrated_variants"]) for r in loci) == summary["rows"]
    gwfm = base / "erythroid14_regenie_gwfm_hg38_20260915/traits" / trait
    parpath = gwfm / "results" / f"{trait}_hg38.parRes"
    with parpath.open() as handle:
        header = handle.readline().split()
        parameters = [dict(zip(header, line.split())) for line in handle if line.strip()]
    global_flags = [r["Parameter"] + "=" + r["GelmanRubin_R"] for r in parameters
                    if not math.isfinite(float(r["GelmanRubin_R"])) or float(r["GelmanRubin_R"]) > 1.2]
    sd_flags = [r["Parameter"] for r in parameters if not math.isfinite(float(r["SD"]))]
    qcpath = gwfm / "qc" / ("paired_comparison.json" if trait == "MCH" else "postfit.json")
    gwfm_qc = json.loads(qcpath.read_text())
    counts = gwfm_qc.get("counts", {})
    provenance = json.loads((integrated / "input_metadata.json").read_text())
    gctb_input = gwfm / "results" / f"{trait}_hg38.forward.snpRes.gz"
    old = provenance[str(gctb_input)]
    unchanged = gctb_input.stat().st_size == old["bytes"] and gctb_input.stat().st_mtime_ns == old["mtime_ns"]
    row = dict(
        trait=trait, integrated_rows=summary["rows"], integrated_loci=len(loci),
        integration_success=(integrated / "success").exists(),
        ordinary_loci=sum(x["scope"] == "ordinary" for x in loci),
        oversized_loci=sum(x["scope"] == "oversized" for x in loci),
        finemap_artifact_complete=sum(x["finemap_artifact_complete"] for x in loci),
        finemap_incomplete=sum(not x["finemap_artifact_complete"] for x in loci),
        kmax10_screen_loci=sum(x["kmax10_saturation_screen"] == "True" for x in loci),
        oversized_kmax10_screen_loci=sum(x["scope"] == "oversized" and x["kmax10_saturation_screen"] == "True" for x in loci),
        susie_converged=sum(x["susie_status"] == "converged" for x in loci),
        susie_nonconverged=sum(x["susie_status"] == "nonconverged" for x in loci),
        susie_other=sum(x["susie_status"] not in ("converged", "nonconverged") for x in loci),
        gctb_forward_export_exists=nonempty(gctb_input),
        gctb_input_unchanged_size_mtime=unchanged,
        gctb_global_rhat_flags=";".join(global_flags),
        gctb_nonfinite_parameter_sd=";".join(sd_flags),
        gctb_all_variant_rhat_gt12=counts.get("rhat_gt_1_2", "unknown_paired_pilot"),
        gctb_skeptical_snps=gwfm_qc.get("skeptical_snps", gwfm_qc.get("hg38_skeptical_snps")),
        genetic_scope="FINEMAP_regional_universe_not_genomewide_GCTB",
        scientific_status="screening_only_search_LD_and_global_convergence_not_certified",
    )
    assert row["integration_success"] and unchanged and row["finemap_incomplete"] == 0
    return row, loci


def main(args):
    args.out.mkdir(parents=True, exist_ok=False)
    rows, loci = [], []
    for trait in ERYTHROID_TRAITS:
        row, region_rows = audit_trait(args.base, args.panel, trait)
        rows.append(row)
        loci.extend(region_rows)
        print(json.dumps(row), flush=True)
    write_table(args.out / "trait_method_qc.tsv", rows)
    write_table(args.out / "locus_artifact_qc.tsv", loci)
    summary = dict(
        status="artifact_audit_passed_not_scientific_certification", traits=list(ERYTHROID_TRAITS),
        loci=len(loci), finemap_artifact_complete=sum(r["finemap_artifact_complete"] for r in rows),
        oversized_loci=sum(r["oversized_loci"] for r in rows),
        kmax10_screen_loci=sum(r["kmax10_screen_loci"] for r in rows),
        susie_statuses=dict(Counter(x["susie_status"] for x in loci)),
        gctb_globally_flagged_traits=[r["trait"] for r in rows if r["gctb_global_rhat_flags"]],
        limitations="FINEMAP marker/header/manifest audit, not full revalidation of every source SNP or search convergence. Projection separately scans all integrated probabilities. No GWFM refit or SuSiE recovery.",
    )
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    main(parser.parse_args())
