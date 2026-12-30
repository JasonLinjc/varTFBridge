#!/usr/bin/env python3
"""Resumable significant-SNV AlphaGenome inference, gated by saved API controls.

No API calls or credentials are used. Scores follow the frozen 32-variant pilot.
"""

import argparse
import fcntl
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import time
import warnings

import numpy as np

from validate_local_alphagenome import LENGTH, SCORERS, bounds, save, sha

KEYS = ["chrom", "pos", "ref", "alt"]
FASTA = "/__vartfbridge__/models/epinformer/data/reference/hg38/hg38.fa"
CHECKPOINT = "/__vartfbridge__/models/chorus/downloads/alphagenome_pt/model_all_folds.safetensors"
METADATA = "/__vartfbridge__/models/chorus/chorus/oracles/alphagenome_source/alphagenome_tracks.json"
MODEL_SHA = {
    "model.py": "7bd0db90c8d9d973e1d98bf1ca9188c5d97fc0aba40ec1e494a5de63a23e2982",
    "heads.py": "3f99a8ca17e8f45d4eba2a977bbca62fa1100e7c19c55345c2891f4a05f2ebed",
    "config.py": "ccf9099f60f016f09ded0a1746cb56354d63c9bcafde7ebddf41892596c91c03",
}


def atomic_npz(path, **arrays):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".npz.tmp")
    with tmp.open("wb") as handle:
        np.savez_compressed(handle, **arrays)
    tmp.replace(path)


def read_json(path):
    return json.loads(path.read_text())


def load(root):
    manifest = read_json(root / "manifest.json")
    for name, digest in manifest["files"].items():
        assert sha(root / name) == digest, name
    with np.load(root / "variants.npz", allow_pickle=False) as z:
        variants = {k: z[k] for k in KEYS}
    assert len(variants["pos"]) == manifest["n_variants"]
    return manifest, variants, read_json(root / "tracks.json")


def variant_at(variants, index):
    return {k: (int(variants[k][index]) if k == "pos" else str(variants[k][index])) for k in KEYS}


def interval_start(pos):
    return ((pos - 1) // 128) * 128 + 64 - LENGTH // 2


def padded_sequence(fasta, chrom, start, length=LENGTH):
    """Fetch a fixed-length context, explicitly padding chromosome boundaries."""
    end = start + length
    size = len(fasta[chrom])
    assert end > 0 and start < size
    return ("N" * max(0, -start) + str(fasta[chrom][max(0, start):min(size, end)])
            + "N" * max(0, end - size))


def prepare(args):
    import pandas as pd
    import polars as pl
    import pysam
    import shutil

    root = args.root
    root.mkdir(parents=True, exist_ok=False)
    pilot = args.pilot
    plan = read_json(pilot / "plan.json")
    control = read_json(pilot / "input.json")
    assert sha(pilot / "input.json") == plan["input_sha256"]
    frame = pl.read_parquet(args.source).select(KEYS)
    frame = frame.sort(pl.col("chrom").cast(pl.Int32), "pos", "ref", "alt")
    assert frame.height == 349570 and frame.unique().height == frame.height
    variants = {k: frame[k].to_numpy() for k in KEYS}
    variants["chrom"] = variants["chrom"].astype("U2")
    for k in ("ref", "alt"):
        assert all(x in "ACGT" and len(x) == 1 for x in frame[k])
        variants[k] = variants[k].astype("U1")
    assert np.all(variants["ref"] != variants["alt"])
    fasta = pysam.FastaFile(str(args.fasta))
    boundary = 0
    for v in frame.iter_rows(named=True):
        c, pos = "chr" + v["chrom"], v["pos"]
        assert fasta.fetch(c, pos - 1, pos).upper() == v["ref"], v
        start = interval_start(pos)
        boundary += int(start < 0 or start + LENGTH > fasta.get_reference_length(c))
    atomic_npz(root / "variants.npz", **variants)
    save(root / "tracks.json", control["tracks"])
    save(root / "pilot_input.json", control)
    save(root / "pilot_plan.json", plan)
    control_ids = [v["variant_id"] for v in control["variants"]]
    track_keys = [(t["scorer"], t["track_index"], t["name"], t["strand"]) for t in control["tracks"]]
    arrays = {}
    for source in ("model_api", "atlas"):
        marker = read_json(pilot / source / "complete.json")
        assert sha(pilot / source / "scores.tsv") == marker["scores_sha256"]
        data = pd.read_csv(pilot / source / "scores.tsv", sep="\t")
        series = data.set_index(["variant_id", "scorer", "track_index", "name", "strand"])["score"]
        assert series.index.is_unique and len(series) == len(control_ids) * len(track_keys)
        arrays[source] = np.array([[series.loc[(v,) + t] for t in track_keys] for v in control_ids], dtype=np.float64)
        assert np.isfinite(arrays[source]).all()
    atomic_npz(root / "pilot_reference.npz", **arrays)
    for name in ("predict_significant_local.py", "validate_local_alphagenome.py", "run_significant_local_hpc.sh"):
        shutil.copyfile(Path(__file__).parent / name, root / name)
    names = ["variants.npz", "tracks.json", "pilot_input.json", "pilot_plan.json", "pilot_reference.npz",
             "predict_significant_local.py", "validate_local_alphagenome.py", "run_significant_local_hpc.sh"]
    manifest = {
        "n_variants": frame.height, "n_tracks": len(track_keys), "n_shards": args.shards,
        "batch_size": 128, "partition": "gpu31", "max_concurrent_gpus": 4,
        "source": str(args.source.resolve()), "source_sha256": sha(args.source),
        "selection": "MAF >= 0.01 and P <= 5e-8 in any of the 14 erythroid REGENIE traits; unique exact allele keys",
        "context_bp": LENGTH, "orientation": "forward", "context_rule": "containing 128bp bin center; N-pad beyond reference boundaries",
        "variants_with_boundary_padding": boundary,
        "score": "log2(1+sum(ALT))-log2(1+sum(REF)); raw, no quantile or AVI transformation",
        "scorers": plan["scorers"], "checkpoint_sha256": plan["checkpoint_sha256"],
        "model_source_sha256": MODEL_SHA, "fasta": FASTA, "checkpoint": CHECKPOINT, "metadata": METADATA,
        "fai_sha256": "3b425de206296a5c8053023fa5ca61da43cfe78c1737c12e58c83367c7e83c21",
        "fasta_size": 3273481150, "fasta_mtime_ns": 1774783185000000000,
        "files": {n: sha(root / n) for n in names}, "created_at": time.time(),
    }
    save(root / "manifest.json", manifest)
    print(json.dumps({k: manifest[k] for k in ("n_variants", "n_tracks", "n_shards", "variants_with_boundary_padding")}))


def check_resources(manifest, tracks):
    import alphagenome_pytorch
    assert sha(CHECKPOINT) == manifest["checkpoint_sha256"]
    package = Path(alphagenome_pytorch.__file__).parent
    for name, digest in manifest["model_source_sha256"].items():
        assert sha(package / name) == digest, name
    assert sha(FASTA + ".fai") == manifest["fai_sha256"]
    stat = Path(FASTA).stat()
    assert stat.st_size == manifest["fasta_size"] and stat.st_mtime_ns == manifest["fasta_mtime_ns"]
    catalog = read_json(Path(METADATA))
    for t in tracks:
        matched = [r for r in catalog if r["output_type"] == t["scorer"] and r["local_index"] == t["track_index"]]
        assert len(matched) == 1 and all(matched[0][k] == t[k] for k in ("name", "strand")), t


class Predictor:
    def __init__(self, manifest, tracks):
        import torch
        from pyfaidx import Fasta
        from alphagenome_pytorch import AlphaGenome
        from alphagenome_pytorch.config import DtypePolicy

        check_resources(manifest, tracks)
        self.torch = torch
        torch.set_num_threads(4)
        assert torch.cuda.is_available()
        assert torch.cuda.is_bf16_supported(), "The validated mixed-precision configuration requires native BF16 support"
        begin = time.monotonic()
        with warnings.catch_warnings():
            warnings.filterwarnings("error", message=".*missing track_means.*")
            self.model = AlphaGenome.from_pretrained(CHECKPOINT, dtype_policy=DtypePolicy.mixed_precision(), device="cuda").eval()
        self.model.requires_grad_(False)
        self.load_seconds = time.monotonic() - begin
        self.tracks = tracks
        self.indices = {s: [t["track_index"] for t in tracks if t["scorer"] == s] for s in SCORERS}
        for scorer, (head, _, _) in SCORERS.items():
            means = [b for n, b in self.model.heads[head].named_buffers() if "track_means" in n]
            assert means
            for b in means:
                assert torch.isfinite(b[0, self.indices[scorer]]).all() and (b[0, self.indices[scorer]] > 0).all()
        self.fasta = Fasta(FASTA, as_raw=True, sequence_always_upper=True, rebuild=False)
        self.lut = np.zeros((256, 4), dtype=np.float32)
        for i, base in enumerate(b"ACGT"):
            self.lut[base, i] = 1

    def predict(self, v):
        torch = self.torch
        begin = time.monotonic()
        start = interval_start(v["pos"])
        deletion_extension = max(0, len(v["ref"]) - len(v["alt"]))
        sequence = padded_sequence(
            self.fasta, "chr" + v["chrom"], start, LENGTH + deletion_extension
        )
        offset = v["pos"] - 1 - start
        assert len(sequence) == LENGTH + deletion_extension
        assert sequence[offset:offset + len(v["ref"])] == v["ref"], v
        if "reference_sequence_sha256" in v:
            assert hashlib.sha256(sequence.encode()).hexdigest() == v["reference_sequence_sha256"]
        ref_sequence = sequence[:LENGTH]
        alt_sequence = (
            sequence[:offset] + v["alt"] + sequence[offset + len(v["ref"]):]
        )[:LENGTH]
        assert len(ref_sequence) == len(alt_sequence) == LENGTH
        sums = []
        for allele_sequence in (ref_sequence, alt_sequence):
            encoded = self.lut[np.frombuffer(allele_sequence.encode(), dtype=np.uint8)]
            x = torch.from_numpy(encoded).unsqueeze(0).cuda()
            allele_sums = []
            with torch.inference_mode():
                pred = self.model.predict(x, organism_index=0, heads=tuple(s[0] for s in SCORERS.values()),
                                          resolutions=(1, 128), channels_last=True)
                for scorer, (head, res, width) in SCORERS.items():
                    lo, hi = bounds(offset, res, width)
                    y = pred[head][res][0, lo:hi, :][:, self.indices[scorer]].float()
                    assert torch.isfinite(y).all() and (y >= 0).all()
                    allele_sums.append(y.sum(0).cpu().numpy())
                del pred, x
            torch.cuda.synchronize()
            sums.append(np.concatenate(allele_sums))
        ref, alt = sums
        score = np.log2(1 + alt) - np.log2(1 + ref)
        assert np.isfinite(score).all()
        return score, ref, alt, time.monotonic() - begin

    def stats(self):
        torch = self.torch
        return {"gpu": torch.cuda.get_device_name(), "gpu_memory_bytes": torch.cuda.get_device_properties(0).total_memory,
                "peak_gpu_memory_bytes": torch.cuda.max_memory_allocated(), "model_load_seconds": self.load_seconds,
                "torch_version": torch.__version__, "port_version": importlib.metadata.version("alphagenome-pytorch")}


def batch_ranges(n, shards, shard, batch_size):
    lo, hi = n * shard // shards, n * (shard + 1) // shards
    return [np.arange(i, min(i + batch_size, hi), dtype=np.int64) for i in range(lo, hi, batch_size)]


def validate_batch(path, indices, digest, n_tracks):
    with np.load(path, allow_pickle=False) as z:
        assert str(z["manifest_sha256"]) == digest
        assert np.array_equal(z["indices"], indices)
        arrays = {k: z[k] for k in ("score", "ref_sum", "alt_sum", "seconds")}
    for k in ("score", "ref_sum", "alt_sum"):
        assert arrays[k].shape == (len(indices), n_tracks) and np.isfinite(arrays[k]).all()
    assert arrays["seconds"].shape == (len(indices),) and np.all(arrays["seconds"] > 0)
    assert (arrays["ref_sum"] >= 0).all() and (arrays["alt_sum"] >= 0).all()
    alt_log = np.log2(1 + arrays["alt_sum"])
    ref_log = np.log2(1 + arrays["ref_sum"])
    # NumPy log2 implementations can round float32 differently on HPC and Mac CPUs.
    # Allow only a few arithmetic ulps; file hashes still require exact saved bytes.
    rounding = 4 * np.finfo(np.float32).eps * np.maximum(1, np.abs(alt_log) + np.abs(ref_log))
    assert np.all(np.abs(arrays["score"] - (alt_log - ref_log)) <= rounding)
    return arrays


def gate(root, manifest, tracks, digest):
    control = read_json(root / "pilot_input.json")
    limits = read_json(root / "pilot_plan.json")["pilot_criteria"]
    predictor = Predictor(manifest, tracks)
    result = [predictor.predict(v) for v in control["variants"]]
    score, ref, alt, seconds = map(np.array, zip(*result))
    atomic_npz(root / "gate_scores.npz", score=score, ref_sum=ref, alt_sum=alt, seconds=seconds)
    metrics = []
    with np.load(root / "pilot_reference.npz", allow_pickle=False) as z:
        for reference in ("model_api", "atlas"):
            for scorer in SCORERS:
                columns = [i for i, t in enumerate(tracks) if t["scorer"] == scorer]
                a, b = score[:, columns].ravel(), z[reference][:, columns].ravel()
                meaningful = np.abs(b) >= limits["meaningful_effect_absolute_cutoff"]
                r = float(np.corrcoef(a, b)[0, 1])
                within = float(np.mean(np.abs(a-b) <= limits["raw_abs_tolerance"] + limits["raw_relative_tolerance"] * np.abs(b)))
                direction = float(np.mean(np.sign(a[meaningful]) == np.sign(b[meaningful])))
                passed = (np.sum(meaningful) >= 5 and np.isfinite(r) and r >= limits["pearson_if_dynamic_range_sufficient"]
                          and within >= limits["minimum_within_tolerance_fraction"]
                          and direction >= limits["minimum_meaningful_direction_agreement"])
                metrics.append({"reference": reference, "scorer": scorer, "pearson": r,
                                "within_tolerance": within, "meaningful_direction": direction, "pass": bool(passed)})
    report = {"manifest_sha256": digest, "passed": all(m["pass"] for m in metrics), "metrics": metrics,
              "median_seconds_excluding_first": float(np.median(seconds[1:])), "hardware": predictor.stats(),
              "score_sha256": sha(root / "gate_scores.npz"), "finished_at": time.time()}
    save(root / "gate.json", report)
    print(json.dumps(report), flush=True)
    assert report["passed"], "Production runner did not pass saved API/Atlas control comparison"


def run_shard(root, manifest, variants, tracks, digest, shard):
    gate_report = read_json(root / "gate.json")
    assert gate_report["passed"] and gate_report["manifest_sha256"] == digest
    assert sha(root / "gate_scores.npz") == gate_report["score_sha256"]
    assert 0 <= shard < manifest["n_shards"]
    dest = root / "shards" / f"{shard:03d}"
    dest.mkdir(parents=True, exist_ok=True)
    with (dest / ".lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        ranges = batch_ranges(manifest["n_variants"], manifest["n_shards"], shard, manifest["batch_size"])
        files, total, timings = {}, 0, []
        predictor = None
        for number, indices in enumerate(ranges):
            path = dest / f"batch_{number:04d}.npz"
            if not path.exists():
                if predictor is None:
                    predictor = Predictor(manifest, tracks)
                values = [predictor.predict(variant_at(variants, int(i))) for i in indices]
                score, ref, alt, seconds = map(np.array, zip(*values))
                atomic_npz(path, indices=indices, manifest_sha256=np.array(digest),
                           score=score, ref_sum=ref, alt_sum=alt, seconds=seconds)
            arrays = validate_batch(path, indices, digest, len(tracks))
            files[path.name] = sha(path)
            total += len(indices)
            timings.extend(arrays["seconds"].tolist())
            save(dest / "progress.json", {"manifest_sha256": digest, "shard": shard, "variants_completed": total,
                                          "variants_expected": sum(map(len, ranges)), "updated_at": time.time(),
                                          "job_id": os.environ.get("SLURM_JOB_ID")})
            print(f"shard={shard} saved={total}/{sum(map(len, ranges))}", flush=True)
        previous = read_json(dest / "complete.json") if (dest / "complete.json").exists() else {}
        hardware = predictor.stats() if predictor else previous.get("hardware")
        save(dest / "complete.json", {"manifest_sha256": digest, "shard": shard, "variants": total,
                                      "files": files, "hardware": hardware, "median_seconds": float(np.median(timings)),
                                      "job_id": os.environ.get("SLURM_JOB_ID"), "finished_at": time.time()})


def finalize(args):
    """Validate all downloaded shards and join exact-key scores to existing AVI/GPN."""
    import polars as pl
    manifest, variants, tracks = load(args.root)
    digest = sha(args.root / "manifest.json")
    assert sha(args.source) == manifest["source_sha256"]
    gate_report = read_json(args.root / "gate.json")
    assert gate_report["passed"] and gate_report["manifest_sha256"] == digest
    matrix = np.empty((manifest["n_variants"], len(tracks)), dtype=np.float32)
    count = 0
    for shard in range(manifest["n_shards"]):
        dest = args.root / "shards" / f"{shard:03d}"
        complete = read_json(dest / "complete.json")
        assert complete["manifest_sha256"] == digest
        ranges = batch_ranges(manifest["n_variants"], manifest["n_shards"], shard, manifest["batch_size"])
        assert complete["variants"] == sum(map(len, ranges)) and len(complete["files"]) == len(ranges)
        for number, indices in enumerate(ranges):
            path = dest / f"batch_{number:04d}.npz"
            assert sha(path) == complete["files"][path.name]
            arrays = validate_batch(path, indices, digest, len(tracks))
            matrix[indices] = arrays["score"]
            count += len(indices)
    assert count == manifest["n_variants"] and np.isfinite(matrix).all()
    frame = pl.DataFrame(variants)
    # Ordered lists keep track-level effects accessible without 318 duplicated columns.
    for scorer in SCORERS:
        cols = [i for i, t in enumerate(tracks) if t["scorer"] == scorer]
        frame = frame.with_columns(pl.Series("alphagenome_local_k562_" + scorer.lower() + "_raw", matrix[:, cols].tolist(), dtype=pl.List(pl.Float32)))
    frame = frame.with_columns(pl.lit("complete").alias("alphagenome_local_status"))
    out = args.root / "mapped"
    out.mkdir(exist_ok=True)
    outputs, total_associations = {}, 0
    sources = [args.source] + sorted(p for p in args.source.parent.glob("*.parquet") if p != args.source)
    assert len(sources) == 15
    for source in sources:
        data = pl.read_parquet(source)
        joined = data.join(frame, on=KEYS, how="left", validate="m:1", maintain_order="left")
        assert joined.height == data.height and joined["alphagenome_local_status"].eq("complete").all()
        assert joined.select(data.columns).equals(data)
        path = out / source.name
        tmp = path.with_suffix(".parquet.tmp")
        joined.write_parquet(tmp, compression="zstd")
        assert pl.read_parquet(tmp).equals(joined)
        tmp.replace(path)
        outputs[path.name] = {"rows": joined.height, "sha256": sha(path), "source_sha256": sha(source)}
        if source != args.source:
            total_associations += joined.height
    assert total_associations == 1255101
    save(out / "tracks.json", tracks)
    save(out / "complete.json", {"manifest_sha256": digest, "variants": count, "association_rows": total_associations,
                                 "tracks": len(tracks), "files": outputs, "finished_at": time.time()})
    print(json.dumps({"variants": count, "association_rows": total_associations, "outputs": len(outputs)}))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["prepare", "gate", "run", "finalize"])
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--pilot", type=Path)
    p.add_argument("--source", type=Path)
    p.add_argument("--fasta", type=Path)
    p.add_argument("--shards", type=int, default=128)
    p.add_argument("--shard", type=int)
    args = p.parse_args()
    if args.mode == "prepare":
        prepare(args)
    elif args.mode == "finalize":
        finalize(args)
    else:
        manifest, variants, tracks = load(args.root)
        digest = sha(args.root / "manifest.json")
        if args.mode == "gate":
            gate(args.root, manifest, tracks, digest)
        else:
            run_shard(args.root, manifest, variants, tracks, digest, args.shard)


if __name__ == "__main__":
    main()
