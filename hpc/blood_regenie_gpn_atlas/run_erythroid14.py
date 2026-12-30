#!/usr/bin/env python3
"""Run the explicitly selected 14-trait panel with restartable public lookups.

Atlas uses the precomputed API, not fresh model inference. The large GPN files
are checked against the release SHA256 and removed after successful extraction.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import threading
import time

import polars as pl

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts/annotate_regenie_gpn_atlas.py"
REVISION = "a7b13bbf0d2338d74a7e5f0f8466e41ac0722f50"
spec = importlib.util.spec_from_file_location("annotation", SCRIPT)
annotation = importlib.util.module_from_spec(spec)
spec.loader.exec_module(annotation)
KEYS = annotation.KEYS


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def compact_atlas(frame):
    """Global AVI scalars and ordered SHAP vectors; missing is never zero."""
    if frame.select(KEYS + ["scorer"]).unique().height != frame.height:
        raise ValueError("Duplicate global Atlas variant/scorer observations")
    avi = frame.filter(pl.col("scorer") == "AVI_SCORE")
    if avi.filter(pl.col("scores").list.len() != 1).height:
        raise ValueError("AVI must have one score per variant")
    avi = avi.select(
        KEYS + [pl.col("scores").list.get(0).alias("atlas_avi_raw"),
                pl.col("quantiles").list.get(0).alias("atlas_avi_cdf"),
                pl.col("score_missing").alias("atlas_avi_missing")]
    ).with_columns(
        (-10 * (1 - pl.col("atlas_avi_cdf")).clip(lower_bound=1e-7).log10())
        .alias("atlas_avi_phred_from_api_cdf")
    )
    fi = frame.filter(pl.col("scorer") == "AVI_SCORE_FEATURE_IMPORTANCE").select(
        KEYS + [pl.col("scores").alias("atlas_avi_feature_importance"),
                pl.col("score_missing").alias("atlas_avi_feature_importance_missing")]
    )
    return avi.join(fi, on=KEYS, how="full", coalesce=True, validate="1:1")


class Run:
    def __init__(self, args):
        self.args = args
        self.root = Path(args.output).resolve()
        self.manifest = annotation.read_manifest(args.manifest, partial=True)
        reference_manifest = annotation.read_manifest(
            REPO / "hpc/blood_regenie_gpn_atlas/local_14.tsv", partial=True
        )
        if set(self.manifest.trait) != set(reference_manifest.trait):
            raise ValueError("This runner requires the selected 14 erythroid traits")
        self.logs = self.root / "logs"
        self.logs.mkdir(parents=True, exist_ok=True)
        self.control = self.root / "driver_v2"
        self.env = dict(os.environ, POLARS_MAX_THREADS="4")
        if os.environ.get("HTTPS_PROXY"):
            self.env.setdefault("grpc_proxy", os.environ["HTTPS_PROXY"])
        self.state = {"pid": os.getpid(), "panel": "14 erythroid REGENIE traits",
                      "maf": 0.01, "gpn_revision": REVISION, "stages": {}}
        self.status_lock = threading.Lock()
        release = REPO / "reports/blood_regenie_gpn_atlas_20260912/gpn_release.json"
        self.resources = {x["path"]: x for x in json.loads(release.read_text())["parquet"]["files"]}
        annotation.checkpoint(self.control, {
            "manifest": annotation.identity(args.manifest),
            "source_files": [annotation.identity(x) for x in self.manifest.source_file],
            "fasta": annotation.identity(args.fasta), "revision": REVISION,
            "release_sha256": sha256(release), "driver_sha256": sha256(__file__),
            "atlas_scorers": ["AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"],
            "atlas_workers": args.atlas_workers, "atlas_batch_size": 1000,
            "atlas_pacer_sha256": sha256(Path(__file__).with_name("atlas_paced.py")),
            "atlas_initial_requests_per_second": 12,
        })

    def status(self, stage, status, **extra):
        with self.status_lock:
            self.state["stages"][stage] = dict(status=status, updated_at=time.time(), **extra)
            annotation.write_json(self.control / "status.json", self.state)
        print(f"{stage}: {status}", flush=True)

    def command(self, name, args, python=None):
        with (self.logs / f"{name}.log").open("a") as log:
            subprocess.run([python or sys.executable, str(SCRIPT), *map(str, args)],
                           check=True, cwd=REPO, env=self.env, stdout=log, stderr=log)

    def prepare(self):
        if self.args.wait_prepared:
            self.status("prepare", "waiting for already running preparation")
            deadline = time.monotonic() + self.args.wait_prepared
            while not all((self.root / "prepared" / t / "complete.json").exists()
                          for t in self.manifest.trait):
                if time.monotonic() > deadline:
                    raise TimeoutError("Preparation did not finish; see logs/prepare.log")
                time.sleep(15)
        else:
            self.status("prepare", "running")
            self.command("prepare", ["prepare", "--manifest", self.args.manifest,
                         "--fasta", self.args.fasta, "--output", self.root, "--allow-partial"])
        self.status("prepare", "complete")
        if not (self.root / "variants/complete.json").exists():
            self.command("union", ["union", "--manifest", self.args.manifest,
                         "--output", self.root, "--allow-partial"])
        else:
            # Preserve shard identities needed by already completed GPN lookups.
            previous = json.loads((self.root / "variants/config.json").read_text())
            expected = dict(zip(self.manifest.trait, self.manifest.source_file))
            if {x["trait"] for x in previous["inputs"]} != set(expected):
                raise ValueError("Existing union has a different trait panel")
            for item in previous["inputs"]:
                if item["config"]["source"] != annotation.identity(expected[item["trait"]]):
                    raise ValueError("Existing union source changed")
                if (item["config"]["fasta"] != annotation.identity(self.args.fasta)
                        or item["config"]["maf"] != 0.01 or item["config"]["limit_rows"] is not None):
                    raise ValueError("Existing union reference or inclusion settings changed")
        self.status("union", "complete", **json.loads((self.root / "variants/complete.json").read_text()))

    def gpn(self):
        self.status("gpn", "running")
        for variant_file in sorted((self.root / "variants").glob("chr*.parquet"),
                                   key=lambda p: p.stat().st_size):
            chrom = variant_file.stem.removeprefix("chr")
            for model, name in annotation.MODELS.items():
                dest = self.root / "gpn" / f"chr{chrom}" / model
                if (dest / f"gpn_{model}_chr{chrom}.parquet").exists():
                    continue
                relative = f"data/gpn-star-hg38-{name}-200m/llr/llr_chr{chrom}.parquet"
                resource = self.resources[relative]
                cache = self.root / "resource_cache" / relative
                cache.parent.mkdir(parents=True, exist_ok=True)
                if not cache.exists():
                    if shutil.disk_usage(self.root).free < resource["size"] + 2 * 1024**3:
                        raise OSError("Insufficient free space for the next GPN chromosome file")
                    temporary = cache.with_suffix(".parquet.part")
                    url = f"https://huggingface.co/datasets/songlab/gpn-star-scores/resolve/{REVISION}/{relative}"
                    with (self.logs / f"download_gpn_{model}_chr{chrom}.log").open("a") as log:
                        for attempt in range(3):
                            try:
                                subprocess.run(["curl", "-fL", "--retry", "5", "--retry-all-errors",
                                                "--retry-delay", "10", "--connect-timeout", "30",
                                                "--max-time", "7200", "-o", str(temporary), url],
                                               check=True, stdout=log, stderr=log, env=self.env)
                                break
                            except subprocess.CalledProcessError:
                                if attempt == 2:
                                    raise
                                pause = 60 * (attempt + 1)
                                self.status("gpn", "waiting for transfer retry", model=model,
                                            chromosome=chrom, retry_after_seconds=pause)
                                time.sleep(pause)
                        self.status("gpn", "running")
                    if temporary.stat().st_size != resource["size"] or sha256(temporary) != resource["sha256"]:
                        raise ValueError(f"Downloaded score file failed release verification: {relative}")
                    temporary.replace(cache)
                elif cache.stat().st_size != resource["size"] or sha256(cache) != resource["sha256"]:
                    raise ValueError(f"Cached score file failed release verification: {relative}")
                self.command(f"gpn_{model}_chr{chrom}", ["gpn", "--variants", variant_file,
                             "--output", dest, "--models", model, "--revision", REVISION,
                             "--score-root", self.root / "resource_cache/data"])
                annotation.write_json(dest / "verified_release.json", resource)
                cache.unlink()
        self.status("gpn", "complete")

    def atlas(self):
        self.status("atlas", "running")
        command = [self.args.api_python, str(Path(__file__).with_name("atlas_paced.py")),
                     "--variants", str(self.root / "variants/union.parquet"),
                     "--scorers", "AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE",
                     "--api-key-file", self.args.api_key_file, "--output", str(self.root / "atlas"),
                     "--batch-size", "1000", "--workers", str(self.args.atlas_workers)]
        with (self.logs / "atlas_paced.log").open("a") as log:
            subprocess.run(command, check=True, cwd=REPO, env=self.env, stdout=log, stderr=log)
        self.status("atlas", "complete")

    def finalize(self):
        self.status("finalize", "running")
        compact = self.root / "atlas_compact"
        compact.mkdir(exist_ok=True)
        for path in sorted((self.root / "atlas").glob("batch-*.parquet")):
            out = compact / path.name
            if not out.exists():
                annotation.save_parquet(compact_atlas(pl.read_parquet(path)), out)
        out = self.root / "variant_annotations"
        out.mkdir(exist_ok=True)
        for path in sorted((self.root / "variants").glob("chr*.parquet")):
            chrom = path.stem.removeprefix("chr")
            frame = pl.read_parquet(path)
            for model in annotation.MODELS:
                scores = pl.read_parquet(self.root / "gpn" / f"chr{chrom}" / model /
                                         f"gpn_{model}_chr{chrom}.parquet")
                frame = frame.join(scores, on=KEYS, how="left", validate="1:1")
            scores = pl.scan_parquet(str(compact / "batch-*.parquet")).filter(
                pl.col("chrom") == chrom).collect(engine="streaming")
            frame = frame.join(scores, on=KEYS, how="left", validate="1:1")
            if frame["atlas_avi_raw"].null_count():
                raise ValueError(f"Atlas AVI incomplete on chromosome {chrom}")
            if frame["atlas_avi_feature_importance"].null_count():
                raise ValueError(f"Atlas feature attributions incomplete on chromosome {chrom}")
            annotation.save_parquet(frame, out / path.name)
        annotation.write_json(out / "complete.json", {
            "unique_variants": json.loads((self.root / "variants/complete.json").read_text())["unique_variants"],
            "atlas_feature_order": "../atlas/scorer_metadata.json",
            "association_keys": "../prepared/<trait>/part-*.parquet",
            "note": "Join to preserved trait associations using chrom,pos,ref,alt; no GWAS fields were changed.",
        })
        scores = pl.read_parquet(sorted(out.glob("chr*.parquet")))
        for trait in self.manifest.trait:
            source = self.root / "prepared" / trait
            dest = self.root / "annotated" / trait
            dest.mkdir(parents=True, exist_ok=True)
            total = scored = 0
            for path in sorted(source.glob("part-*.parquet")):
                if shutil.disk_usage(self.root).free < 2 * 1024**3:
                    raise OSError("Low disk space; completed annotation parts were preserved")
                frame = pl.read_parquet(path)
                joined = frame.join(scores, on=KEYS, how="left", validate="m:1", maintain_order="left")
                if joined.height != frame.height:
                    raise ValueError(f"Association join changed row count: {trait}")
                eligible = joined.filter(pl.col("annotation_status") == "ready")
                if eligible["atlas_avi_raw"].null_count():
                    raise ValueError(f"Common SNV missing Atlas annotation: {trait}")
                annotation.save_parquet(joined, dest / path.name)
                total += joined.height
                scored += eligible.height
            annotation.write_json(dest / "complete.json", {"rows": total, "common_snv_rows": scored})
        self.status("finalize", "complete")

    def run(self):
        self.prepare()
        failures = []
        with ThreadPoolExecutor(max_workers=2) as pool:
            futures = {pool.submit(method): name for name, method in [("gpn", self.gpn), ("atlas", self.atlas)]}
            for future in as_completed(futures):
                name = futures[future]
                try:
                    future.result()
                except Exception as error:
                    failures.append(name)
                    self.status(name, "failed", error=type(error).__name__, log_directory=str(self.logs))
        if failures:
            raise RuntimeError(f"Incomplete stages: {', '.join(failures)}. Completed shards are resumable.")
        self.finalize()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", required=True)
    p.add_argument("--manifest", default=str(REPO / "hpc/blood_regenie_gpn_atlas/local_14.tsv"))
    p.add_argument("--fasta", default=str(REPO / "data/reference/hg38.fa"))
    p.add_argument("--api-key-file", default=str(REPO / "ALPHA_GENOME_API_KEY"))
    p.add_argument("--api-python", default="/__vartfbridge__/atlas_venv/bin/python")
    p.add_argument("--atlas-workers", type=int, default=10)
    p.add_argument("--wait-prepared", type=int, default=0,
                   help="Wait up to this many seconds for an already running preparation")
    args = p.parse_args()
    if args.atlas_workers < 1 or args.wait_prepared < 0:
        p.error("Invalid worker count or preparation wait")
    Run(args).run()


if __name__ == "__main__":
    main()
