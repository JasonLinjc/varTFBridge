#!/usr/bin/env python3
"""Inventory every prepared locus, then submit smoke-gated bounded arrays."""
import argparse
import csv
import json
import subprocess
from pathlib import Path

from prepare import MANIFEST, write_tsv

SBATCH = "/__vartfbridge__/slurm/sbatch"


def inventory(root):
    with (root / "run_metadata/traits_29.tsv").open() as handle:
        traits = list(csv.DictReader(handle, delimiter="\t"))
    assert len(traits) == 29
    rows = []
    for t in traits:
        name = t["trait"]
        qc = json.loads((root / "qc" / f"{name}.json").read_text())
        assert qc["analysis_n"] == 408112
        with (root / "trait_manifests" / f"{name}.tsv").open() as handle:
            current = list(csv.DictReader(handle, delimiter="\t"))
        assert len(current) == qc["counts"]["regions"]
        rows.extend(current)
    rows.sort(key=lambda r: (r["trait"], int(r["chrom"]), int(r["start"])))
    for i, row in enumerate(rows):
        row["task_id"] = i
    metadata = root / "run_metadata"
    write_tsv(metadata / "all_loci.tsv", rows, MANIFEST)
    eligible = [r for r in rows if 50 <= int(r["n_variants_raw"]) <= 30000]
    review = [dict(r, review_reason="too_few_variants" if int(r["n_variants_raw"]) < 50 else "large_region_needs_boundary_or_memory_review")
              for r in rows if not 50 <= int(r["n_variants_raw"]) <= 30000]
    write_tsv(metadata / "size_review.tsv", review, MANIFEST + ["review_reason"])
    counts = {t["trait"]: dict(total=sum(r["trait"] == t["trait"] for r in rows),
                               scheduled=sum(r["trait"] == t["trait"] for r in eligible)) for t in traits}
    summary = dict(traits=29, total_loci=len(rows), eligible_loci=len(eligible),
                   size_review=len(review), per_trait=counts,
                   candidate_panel_priority="pending_separate_transfer_authorization",
                   max_parallel_loci=16, max_causal=10, max_variants=30000)
    (metadata / "inventory.json").write_text(json.dumps(summary, indent=2) + "\n")
    return eligible, summary


def submit(root, script_dir, eligible):
    journal = root / "run_metadata/method_jobs.tsv"
    if journal.exists():
        raise RuntimeError("Submission journal exists; inspect before recovery")
    journal.write_text("stage\tjob_id\tmanifest\tloci\n")

    def sbatch(stage, manifest, n, dependency=None, wrap=None):
        cmd = [SBATCH, "--parsable", "--partition=cpu2", f"--job-name=b29_{stage}",
               f"--chdir={root}", f"--output={root}/logs/{stage}_%A_%a.log"]
        if dependency:
            cmd += [f"--dependency={dependency}"]
        if wrap:
            cmd += ["--cpus-per-task=1", "--mem=8G", "--time=04:00:00", f"--wrap={wrap}"]
        else:
            cmd += [f"--array=0-{n-1}%16", "--cpus-per-task=8", "--mem=128G", "--time=72:00:00",
                    str(script_dir / "run_locus.sh"), str(manifest), str(root), str(script_dir)]
        job = subprocess.check_output(cmd, text=True).strip()
        with journal.open("a") as handle:
            handle.write(f"{stage}\t{job}\t{manifest or ''}\t{n}\n")
        print(stage, job, n, flush=True)
        return job

    if not eligible:
        raise RuntimeError("No loci pass preparation size limits")
    # Test two representative, moderate-size regions before releasing thousands
    # of jobs. Private FOODIE candidates are not embedded or transferred here.
    moderate = [r for r in eligible if 1000 <= int(r["n_variants_raw"]) <= 5000]
    pool = moderate or eligible
    smoke = sorted(pool, key=lambda r: (float(r["lead_p"]), int(r["n_variants_raw"])))[:2]
    smoke = [dict(r, task_id=i) for i, r in enumerate(smoke)]
    smoke_path = root / "run_metadata/smoke_loci.tsv"
    write_tsv(smoke_path, smoke, MANIFEST)
    smoke_job = sbatch("smoke", smoke_path, len(smoke))
    sbatch("smoke_qc", None, 0, f"afterok:{smoke_job}",
           f"python3 '{script_dir}/release_gate.py' --root '{root}'")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--submit", action="store_true")
    a = p.parse_args()
    eligible, summary = inventory(a.root)
    print(json.dumps(summary, indent=2), flush=True)
    if a.submit:
        submit(a.root, Path(__file__).resolve().parent, eligible)


if __name__ == "__main__":
    main()
