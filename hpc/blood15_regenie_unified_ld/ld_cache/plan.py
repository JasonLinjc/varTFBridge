#!/usr/bin/env python3
"""Freeze exact extraction matches and verify representative native alleles."""
from pathlib import Path
from collections import Counter
import csv
import json
import sys

from cache import native_order, check_summary, reference, rows, sha, ld_for_locus

root = Path(sys.argv[1]).resolve()
here = Path(__file__).resolve().parent
assigned = set()
for job in rows(root / "jobs.tsv"):
    stage = job["stage"]
    if stage == "standard_0" or stage.startswith(("resume_standard_", "resume_large_")):
        assigned.update(r["index"] for r in rows(root / f"{stage}.tsv"))
loci = {r["locus_id"]: r for r in rows(root / "loci.tsv")}
targets = []
stats = Counter()
for group in rows(root / "reuse_audit_20261114/ld_extract_groups.tsv"):
    candidates = [loci[i] for i in group["region_ids"].split(",")]
    future = [r for r in candidates if r["index"] not in assigned]
    if len(future) < 2:
        continue
    stats["groups"] += 1
    stats["regions"] += len(future)
    stats["max_avoided_builds"] += len(future) - 1
    for r in future:
        loc = root / "traits" / r["trait"] / "loci" / r["locus_id"]
        extract = loc / "variants.extract"
        if sha(extract) != group["extract_sha256"]:
            raise ValueError(f"Frozen extraction changed: {loc}")
        if stats["groups"] == 1:
            prefix = Path(ld_for_locus.LD_PATTERN.format(chrom=r["chrom"]))
            reference(prefix)
            keys = set(extract.read_text().splitlines())
            check_summary(loc, keys, native_order(prefix, keys))
            stats["preflight_loci_validated"] += 1
        targets.append(dict(locus_id=r["locus_id"], sha256=group["extract_sha256"], index=r["index"]))
with (here / "targets.tsv").open("x") as f:
    writer = csv.DictWriter(f, fieldnames=["locus_id", "sha256", "index"], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(targets)
(here / "plan_summary.json").write_text(json.dumps(stats, indent=2) + "\n")
print(dict(stats), flush=True)
