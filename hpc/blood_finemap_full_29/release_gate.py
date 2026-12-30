#!/usr/bin/env python3
"""Separate smoke execution failures from locus-specific nonconvergence."""
import argparse
import subprocess
from pathlib import Path

from collect import evaluate, table
from prepare import MANIFEST, write_tsv


def classify(root, defer_loci=()):
    rows = table(root / "run_metadata/smoke_loci.tsv")
    if not set(defer_loci) <= {r["locus_id"] for r in rows}:
        raise ValueError("Deferred locus is not in the smoke manifest")
    accepted, quarantine = [], []
    for row in rows:
        if row["locus_id"] in defer_loci:
            archived = root / "loci" / row["locus_id"] / "pre_psd_recovery/susie/diagnostics.tsv"
            previous = {r["metric"]: r["value"] for r in table(archived)}
            if previous.get("converged") != "FALSE":
                raise RuntimeError("Deferral requires documented prior nonconvergence")
            quarantine.append(dict(row, reason="prior_nonconvergence_independent_recovery_requires_scientific_review",
                                   disposition="excluded_from_validated_causal_calls_pending_review"))
            continue
        info, s, f = evaluate(root, row)
        if info["execution"] != "both_methods_executed" or not s or not f:
            raise RuntimeError(f"Smoke execution incomplete: {info}")
        if any(x in info["qc_flags"] for x in ("invalid_pip", "duplicate_ids", "variant_set_mismatch")):
            raise RuntimeError(f"Invalid smoke output: {info}")
        if "susie_nonconvergence" in info["qc_flags"]:
            quarantine.append(dict(row, reason=info["qc_flags"],
                                   disposition="excluded_from_validated_causal_calls_pending_review"))
        else:
            accepted.append(row)
    if not accepted:
        raise RuntimeError("No converged smoke locus; do not release workflow")
    meta = root / "run_metadata"
    write_tsv(meta / "smoke_quarantine.tsv", quarantine, MANIFEST + ["reason", "disposition"])
    write_tsv(meta / "validated_smoke_loci.tsv", accepted, MANIFEST)
    return len(accepted), len(quarantine)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--defer-locus", action="append", default=[])
    a = p.parse_args()
    accepted, quarantine = classify(a.root, a.defer_locus)
    print(f"Converged smoke loci: {accepted}; scientifically quarantined: {quarantine}", flush=True)
    subprocess.check_call(["python3", str(Path(__file__).with_name("rolling.py")), "--root", str(a.root)])
