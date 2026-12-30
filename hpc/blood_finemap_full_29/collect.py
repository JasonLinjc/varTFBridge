#!/usr/bin/env python3
"""Stream method PIPs and report execution separately from scientific QC."""
import argparse
import csv
import gzip
import math
from pathlib import Path


def table(path, delimiter="\t"):
    with path.open() as handle:
        if delimiter is None:
            fields = next(handle).split()
            return [dict(zip(fields, line.split())) for line in handle if line.strip()]
        return list(csv.DictReader(handle, delimiter=delimiter))


def evaluate(root, row):
    loc = root / "loci" / row["locus_id"]
    info = dict(row)
    flags = []
    susie, finemap = [], []
    if not 50 <= int(row["n_variants_raw"]) <= 30000:
        info["execution"] = "size_review"
    elif (root / "status" / (row["locus_id"] + ".complete")).exists():
        info["execution"] = "both_methods_executed"
    elif (root / "status" / (row["locus_id"] + ".failed")).exists():
        info["execution"] = "method_failure"
    else:
        info["execution"] = "pending_or_running"
    if (loc / "susie/success").exists():
        susie = table(loc / "susie/pip.tsv")
        diag = {r["metric"]: r["value"] for r in table(loc / "susie/diagnostics.tsv")}
        if diag.get("converged") != "TRUE":
            flags.append("susie_nonconvergence")
        for key in ("causal_limit_review", "boundary_review"):
            if diag.get(key) == "TRUE":
                flags.append(key)
        if diag.get("rss_mismatch_status") != "computed":
            flags.append("rss_mismatch_diagnostic_pending_or_failed")
        else:
            value = float(diag["rss_mismatch_s"])
            if value > .1:
                flags.append("rss_mismatch_s_gt_0.1_review_not_calibrated_test")
        # FINEMAP convergence and larger-L sensitivity remain separate review
        # requirements; file completion alone must never imply causal validity.
    if (loc / "finemap/success").exists():
        finemap = table(loc / "finemap/output.snp", None)
    for data, key, label in ((susie, "pip", "susie"), (finemap, "prob", "finemap")):
        if data and any(not math.isfinite(float(r[key])) or not 0 <= float(r[key]) <= 1 for r in data):
            flags.append(f"{label}_invalid_pip")
        if len({r["rsid"] for r in data}) != len(data):
            flags.append(f"{label}_duplicate_ids")
    if susie and finemap and {r["rsid"] for r in susie} != {r["rsid"] for r in finemap}:
        flags.append("method_variant_set_mismatch")
    info["qc_flags"] = ";".join(flags)
    info["release_status"] = "preliminary_requires_finemap_and_sensitivity_review"
    if "susie_nonconvergence" in flags:
        info["release_status"] = "quarantined_nonconverged_excluded_from_validated_causal_calls"
    info["susie_variants"] = len(susie)
    info["finemap_variants"] = len(finemap)
    return info, susie, finemap


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--validate-manifest", type=Path)
    a = p.parse_args()
    manifest = a.validate_manifest or a.root / "run_metadata/all_loci.tsv"
    rows = table(manifest)
    if a.validate_manifest:
        for row in rows:
            info, s, f = evaluate(a.root, row)
            assert info["execution"] == "both_methods_executed", info
            assert s and f, info
            assert not any(x in info["qc_flags"] for x in
                           ("invalid_pip", "duplicate_ids", "variant_set_mismatch", "susie_nonconvergence")), info
        print(f"Execution smoke QC passed: {len(rows)} loci (not final scientific validation)")
        return
    out = a.root / "collected"
    out.mkdir(exist_ok=True)
    with (out / "locus_status.tsv").open("w") as status, gzip.open(out / "variant_pips.tsv.gz", "wt") as variants:
        sw = None
        fields = ["trait", "locus_id", "rsid", "chromosome", "position", "allele1", "allele2",
                  "beta", "se", "z", "susie_pip", "finemap_pip", "qc_flags"]
        vw = csv.DictWriter(variants, fieldnames=fields, delimiter="\t", lineterminator="\n")
        vw.writeheader()
        for row in rows:
            info, susie, finemap = evaluate(a.root, row)
            if sw is None:
                sw = csv.DictWriter(status, fieldnames=list(info), delimiter="\t", lineterminator="\n")
                sw.writeheader()
            sw.writerow(info)
            fs = {r["rsid"]: r["prob"] for r in finemap}
            ss = {r["rsid"]: r["pip"] for r in susie}
            loc = a.root / "loci" / row["locus_id"]
            if ss or fs:
                for r in table(loc / "summary.tsv"):
                    record = {k: r[k] for k in fields if k in r}
                    record.update(trait=row["trait"], locus_id=row["locus_id"],
                                  susie_pip=ss.get(r["rsid"], ""), finemap_pip=fs.get(r["rsid"], ""),
                                  qc_flags=info["qc_flags"])
                    vw.writerow(record)
    print(f"Collected {len(rows)} locus states")


if __name__ == "__main__":
    main()
