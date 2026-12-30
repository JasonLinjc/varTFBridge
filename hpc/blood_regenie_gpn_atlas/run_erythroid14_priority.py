#!/usr/bin/env python3
"""Resume full annotation with genome-wide-significant common SNVs first."""

import argparse
import importlib.util
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import threading

import polars as pl

BASE = Path(__file__).with_name("run_erythroid14.py")
spec = importlib.util.spec_from_file_location("erythroid_base", BASE)
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
annotation, KEYS, REPO = base.annotation, base.KEYS, base.REPO
SCORERS = ["AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"]
LOG10P_THRESHOLD = -math.log10(5e-8)


def split_queues(union, significant, cached):
    """Partition exact alleles; all full-panel SNVs remain scheduled or cached."""
    union, significant, cached = [x.select(KEYS) for x in (union, significant, cached)]
    for frame in (union, significant, cached):
        if frame.unique().height != frame.height:
            raise ValueError("Queue inputs must have unique allele keys")
        if frame.join(union, on=KEYS, how="anti").height:
            raise ValueError("Queue keys outside the full union")
    priority = significant.join(cached, on=KEYS, how="anti").sort(KEYS)
    remaining = union.join(significant, on=KEYS, how="anti").join(cached, on=KEYS, how="anti").sort(KEYS)
    if cached.height + priority.height + remaining.height != union.height:
        raise ValueError("Queue partition changed full variant coverage")
    return priority, remaining


def completed_keys(raw):
    """A cached variant needs both global scorers; null components remain null."""
    if raw.select(KEYS + ["scorer"]).unique().height != raw.height:
        raise ValueError("Duplicate cached variant/scorer")
    if not set(raw["scorer"].unique().to_list()) <= set(SCORERS):
        raise ValueError("Unexpected cached scorer")
    return raw.group_by(KEYS).len().filter(pl.col("len") == len(SCORERS)).select(KEYS)


class PriorityRun(base.Run):
    def __init__(self, args):
        self.args = args
        self.root = Path(args.output).resolve()
        self.manifest = annotation.read_manifest(args.manifest, partial=True)
        expected = annotation.read_manifest(REPO / "hpc/blood_regenie_gpn_atlas/local_14.tsv", partial=True)
        if set(self.manifest.trait) != set(expected.trait):
            raise ValueError("This runner requires the selected 14 erythroid traits")
        self.logs = self.root / "logs"
        self.logs.mkdir(parents=True, exist_ok=True)
        self.control = self.root / "driver_v3"
        self.env = dict(os.environ, POLARS_MAX_THREADS="4")
        if os.environ.get("HTTPS_PROXY"):
            self.env.setdefault("grpc_proxy", os.environ["HTTPS_PROXY"])
        self.state = {"pid": os.getpid(), "panel": "14 erythroid REGENIE traits",
                      "maf": 0.01, "gpn_revision": base.REVISION, "stages": {}}
        self.status_lock = threading.Lock()
        self.export_lock = threading.Lock()
        release = REPO / "reports/blood_regenie_gpn_atlas_20260912/gpn_release.json"
        self.resources = {x["path"]: x for x in json.loads(release.read_text())["parquet"]["files"]}
        annotation.checkpoint(self.control, {
            "manifest": annotation.identity(args.manifest),
            "source_files": [annotation.identity(x) for x in self.manifest.source_file],
            "fasta": annotation.identity(args.fasta), "revision": base.REVISION,
            "release_sha256": base.sha256(release), "driver_sha256": base.sha256(__file__),
            "base_driver_sha256": base.sha256(BASE), "atlas_scorers": SCORERS,
            "atlas_workers": args.atlas_workers, "atlas_batch_size": 1000,
            "atlas_pacer_sha256": base.sha256(BASE.with_name("atlas_paced.py")),
            "atlas_initial_requests_per_second": 12,
            "priority_p_le": 5e-8,
        })

    def prepare(self):
        super().prepare()
        self.prepare_queues()

    def prepare_queues(self):
        self.status("priority_queues", "preparing")
        self.queues = self.root / "atlas_queues"
        old = sorted((self.root / "atlas").glob("batch-*.parquet"))
        annotation.checkpoint(self.queues, {
            "union": annotation.identity(self.root / "variants/union.parquet"),
            "prepared_configs": [annotation.identity(self.root / "prepared" / t / "config.json")
                                 for t in self.manifest.trait],
            "frozen_old_batches": [annotation.identity(p) for p in old],
            "priority_p_le": 5e-8, "queue_driver_sha256": base.sha256(__file__),
        })
        complete = self.queues / "complete.json"
        if complete.exists():
            info = json.loads(complete.read_text())
            for item in info["queue_files"]:
                if item != annotation.identity(item["path"]):
                    raise ValueError("A frozen queue file changed")
            self.status("priority_queues", "complete", **info["counts"])
            return
        union = pl.read_parquet(self.root / "variants/union.parquet")
        significant = pl.scan_parquet(str(self.root / "prepared/*/part-*.parquet")).filter(
            (pl.col("annotation_status") == "ready") &
            (pl.col("LOG10P").cast(pl.Float64, strict=False) >= LOG10P_THRESHOLD)
        ).group_by(KEYS).agg(
            pl.col("LOG10P").cast(pl.Float64, strict=False).max().alias("max_log10p"),
            pl.col("trait").unique().sort().alias("significant_traits"),
            pl.len().alias("significant_association_rows"),
        ).collect(engine="streaming").sort(KEYS)
        cache_dir = self.root / "atlas_compact_v3/cached"
        cache_dir.mkdir(parents=True, exist_ok=True)
        cached_parts = []
        for path in old:
            raw = pl.read_parquet(path)
            keys = completed_keys(raw)
            cached_parts.append(keys)
            compact = base.compact_atlas(raw.join(keys, on=KEYS, how="semi"))
            annotation.save_parquet(compact, cache_dir / path.name)
        cached = pl.concat(cached_parts) if cached_parts else union.head(0)
        priority, remaining = split_queues(union, significant, cached)
        files = {"significant": significant, "cached": cached,
                 "priority": priority, "remaining": remaining}
        for name, frame in files.items():
            annotation.save_parquet(frame, self.queues / f"{name}.parquet")
        counts = {"all_common_snvs": union.height, "significant_snvs": significant.height,
                  "cached_snvs": cached.height, "priority_pending": priority.height,
                  "remaining_pending": remaining.height,
                  "significant_already_cached": significant.height - priority.height}
        annotation.write_json(complete, {
            "counts": counts,
            "queue_files": [annotation.identity(self.queues / f"{n}.parquet") for n in files],
            "note": "Priority changes processing order only; full common-SNV coverage is preserved.",
        })
        self.status("priority_queues", "complete", **counts)

    def compact_phase(self, phase):
        src = self.root / f"atlas_{phase}"
        dest = self.root / "atlas_compact_v3" / phase
        dest.mkdir(parents=True, exist_ok=True)
        expected = pl.read_parquet(self.queues / f"{phase}.parquet")
        for path in sorted(src.glob("batch-*.parquet")):
            target = dest / path.name
            if not target.exists():
                raw = pl.read_parquet(path)
                keys = completed_keys(raw)
                if keys.height * len(SCORERS) != raw.height:
                    raise ValueError(f"Missing Atlas scorers in {path}")
                annotation.save_parquet(base.compact_atlas(raw), target)
        files = sorted(dest.glob("batch-*.parquet"))
        keys = pl.read_parquet(files, columns=KEYS) if files else expected.head(0)
        if (keys.height != expected.height or keys.unique().height != keys.height
                or expected.join(keys, on=KEYS, how="anti").height):
            raise ValueError(f"Incomplete or duplicate Atlas {phase} coverage")

    def check_metadata(self):
        paths = [self.root / d / "scorer_metadata.json"
                 for d in ("atlas", "atlas_priority", "atlas_remaining")]
        paths = [p for p in paths if p.exists()]
        metadata = [json.loads(p.read_text())["scorers"] for p in paths]
        if metadata and any(m != metadata[0] for m in metadata):
            raise ValueError("Atlas scorer definitions changed between queues")
        return [str(p.relative_to(self.root)) for p in paths]

    def atlas(self):
        for phase in ("priority", "remaining"):
            count = pl.scan_parquet(self.queues / f"{phase}.parquet").select(pl.len()).collect().item()
            self.status("atlas", "running", phase=phase, queued_variants=count)
            if count:
                command = [self.args.api_python, str(BASE.with_name("atlas_paced.py")),
                           "--variants", str(self.queues / f"{phase}.parquet"),
                           "--scorers", *SCORERS, "--api-key-file", self.args.api_key_file,
                           "--output", str(self.root / f"atlas_{phase}"),
                           "--batch-size", "1000", "--workers", str(self.args.atlas_workers)]
                with (self.logs / f"atlas_{phase}.log").open("a") as log:
                    subprocess.run(command, check=True, cwd=REPO, env=self.env, stdout=log, stderr=log)
            self.check_metadata()
            self.compact_phase(phase)
            if phase == "priority":
                annotation.write_json(self.control / "priority_atlas_complete.json", {"phase": phase})
                self.export_priority()
        self.status("atlas", "complete")

    def gpn(self):
        super().gpn()
        if (self.control / "priority_atlas_complete.json").exists():
            self.export_priority()

    def attach_gpn(self, frame):
        for model in annotation.MODELS:
            files = sorted((self.root / "gpn").glob(f"chr*/{model}/gpn_{model}_chr*.parquet"))
            if files:
                scores = pl.read_parquet(files)
                frame = frame.join(scores, on=KEYS, how="left", validate="1:1")
                frame = frame.with_columns(pl.col(f"gpn_{model}_status").fill_null("pending"))
            else:
                frame = frame.with_columns(pl.lit("pending").alias(f"gpn_{model}_status"))
        return frame

    def export_priority(self):
        with self.export_lock:
            self.status("priority_export", "running")
            metadata = self.check_metadata()
            significant = pl.read_parquet(self.queues / "significant.parquet")
            files = [p for phase in ("cached", "priority")
                     for p in sorted((self.root / "atlas_compact_v3" / phase).glob("batch-*.parquet"))]
            atlas = pl.read_parquet(files).join(significant.select(KEYS), on=KEYS, how="semi")
            if (atlas.height != significant.height or atlas.unique(KEYS).height != atlas.height
                    or significant.join(atlas, on=KEYS, how="anti").height):
                raise ValueError("Priority Atlas coverage incomplete")
            frame = self.attach_gpn(significant.join(atlas, on=KEYS, how="left", validate="1:1"))
            out = self.root / "priority_results"
            out.mkdir(parents=True, exist_ok=True)
            annotation.save_parquet(frame, out / "variant_annotations.parquet")
            counts = {}
            for trait in self.manifest.trait:
                associations = pl.scan_parquet(str(self.root / "prepared" / trait / "part-*.parquet")).filter(
                    (pl.col("annotation_status") == "ready") &
                    (pl.col("LOG10P").cast(pl.Float64, strict=False) >= LOG10P_THRESHOLD)
                ).collect(engine="streaming")
                joined = associations.join(frame, on=KEYS, how="left", validate="m:1", maintain_order="left")
                if joined.height != associations.height:
                    raise ValueError("Priority association join changed rows")
                annotation.save_parquet(joined, out / f"{trait}.parquet")
                counts[trait] = joined.height
            pending = {m: frame.filter(pl.col(f"gpn_{m}_status") == "pending").height for m in annotation.MODELS}
            annotation.write_json(out / "status.json", {
                "atlas_complete": True, "unique_common_snvs": frame.height, "p_le": 5e-8,
                "trait_association_rows": counts, "gpn_pending_variants": pending,
                "all_gpn_lookups_complete": not any(pending.values()),
                "atlas_avi_missing_values": frame["atlas_avi_raw"].null_count(),
                "scorer_metadata": metadata,
                "note": "Significant common SNVs only; remaining common SNVs continue in the full run.",
            })
            self.status("priority_export", "complete", variants=frame.height, gpn_pending=pending)

    def finalize(self):
        self.status("finalize", "running")
        metadata = self.check_metadata()
        compact_files = sorted((self.root / "atlas_compact_v3").glob("*/batch-*.parquet"))
        keys = pl.read_parquet(compact_files, columns=KEYS)
        expected = pl.read_parquet(self.root / "variants/union.parquet")
        if (keys.height != expected.height or keys.unique().height != keys.height
                or expected.join(keys, on=KEYS, how="anti").height):
            raise ValueError("Full Atlas coverage does not match the original common-SNV union")
        out = self.root / "variant_annotations"
        out.mkdir(exist_ok=True)
        for path in sorted((self.root / "variants").glob("chr*.parquet")):
            chrom = path.stem.removeprefix("chr")
            frame = pl.read_parquet(path)
            for model in annotation.MODELS:
                scores = pl.read_parquet(self.root / "gpn" / f"chr{chrom}" / model /
                                         f"gpn_{model}_chr{chrom}.parquet")
                frame = frame.join(scores, on=KEYS, how="left", validate="1:1")
            atlas = pl.scan_parquet(compact_files).filter(pl.col("chrom") == chrom).collect(engine="streaming")
            annotation.save_parquet(frame.join(atlas, on=KEYS, how="left", validate="1:1"), out / path.name)
        annotation.write_json(out / "complete.json", {
            "unique_variants": expected.height, "scorer_metadata": metadata,
            "note": "All requested SNVs have both scorer observations; unavailable values remain null.",
        })
        scores = pl.read_parquet(sorted(out.glob("chr*.parquet")))
        for trait in self.manifest.trait:
            dest = self.root / "annotated" / trait
            dest.mkdir(parents=True, exist_ok=True)
            total = scored = 0
            for path in sorted((self.root / "prepared" / trait).glob("part-*.parquet")):
                if shutil.disk_usage(self.root).free < 2 * 1024**3:
                    raise OSError("Low disk space; completed annotation parts were preserved")
                frame = pl.read_parquet(path)
                joined = frame.join(scores, on=KEYS, how="left", validate="m:1", maintain_order="left")
                if joined.height != frame.height:
                    raise ValueError(f"Association join changed row count: {trait}")
                annotation.save_parquet(joined, dest / path.name)
                total += joined.height
                scored += joined.filter(pl.col("annotation_status") == "ready").height
            annotation.write_json(dest / "complete.json", {"rows": total, "common_snv_rows": scored})
        self.export_priority()
        self.status("finalize", "complete")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", required=True)
    p.add_argument("--manifest", default=str(REPO / "hpc/blood_regenie_gpn_atlas/local_14.tsv"))
    p.add_argument("--fasta", default=str(REPO / "data/reference/hg38.fa"))
    p.add_argument("--api-key-file", default=str(REPO / "ALPHA_GENOME_API_KEY"))
    p.add_argument("--api-python", default="/__vartfbridge__/atlas_venv/bin/python")
    p.add_argument("--atlas-workers", type=int, default=10)
    p.add_argument("--wait-prepared", type=int, default=0)
    args = p.parse_args()
    if args.atlas_workers < 1 or args.wait_prepared < 0:
        p.error("Invalid worker count or preparation wait")
    PriorityRun(args).run()


if __name__ == "__main__":
    main()
