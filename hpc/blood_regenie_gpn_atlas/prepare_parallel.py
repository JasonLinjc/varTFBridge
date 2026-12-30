#!/usr/bin/env python3
"""Prepare independent traits in parallel using the same validated stage."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import os
from pathlib import Path
import subprocess
import sys


def main():
    repo = Path(__file__).resolve().parents[2]
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", required=True)
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    if args.workers < 1:
        p.error("Workers must be positive")
    root = Path(args.output).resolve()
    manifests = root / "preparation_manifests"
    manifests.mkdir(parents=True, exist_ok=True)
    with (repo / "hpc/blood_regenie_gpn_atlas/local_14.tsv").open() as stream:
        records = list(csv.DictReader(stream, delimiter="\t"))
    pending = [r for r in records if not (root / "prepared" / r["trait"] / "complete.json").exists()]

    def prepare(record):
        manifest = manifests / f"{record['trait']}.tsv"
        with manifest.open("w") as stream:
            writer = csv.DictWriter(stream, fieldnames=["trait", "source_file"], delimiter="\t")
            writer.writeheader()
            writer.writerow(record)
        with (root / "logs" / f"prepare_{record['trait']}.log").open("a") as log:
            subprocess.run([sys.executable, "-u", str(repo / "scripts/annotate_regenie_gpn_atlas.py"),
                            "prepare", "--manifest", str(manifest), "--fasta", str(repo / "data/reference/hg38.fa"),
                            "--output", str(root), "--allow-partial"],
                           check=True, stdout=log, stderr=log, env=dict(os.environ, POLARS_MAX_THREADS="2"))
        print(f"Completed {record['trait']}", flush=True)

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(prepare, pending))


if __name__ == "__main__":
    main()
