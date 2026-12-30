#!/usr/bin/env python3
"""Compare an isolated local AlphaGenome pilot with Atlas and model API scores."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import time

import numpy as np
import pandas as pd

SCORERS = {"ATAC": ("atac", 1, 501), "DNASE": ("dnase", 1, 501),
           "CHIP_TF": ("chip_tf", 128, 501),
           "CHIP_HISTONE": ("chip_histone", 128, 2001)}
LENGTH = 2**20


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def save(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def bounds(offset, resolution, width):
    n = math.ceil(width / resolution)
    start = offset // resolution - n // 2
    return start, start + n


def prepare(args):
    import polars as pl
    import pysam

    root = args.output
    root.mkdir(parents=True, exist_ok=False)
    frame = pl.read_parquet(args.variants)
    fasta = pysam.FastaFile(str(args.fasta))
    frame = frame.filter(pl.col("pos") > LENGTH // 2 + 128)
    chosen, regions = [], set()

    def add(row, reason):
        chrom = "chr" + row["chrom"]
        start = ((row["pos"] - 1) // 128) * 128 + 64 - LENGTH // 2
        if start + LENGTH > fasta.get_reference_length(chrom):
            return False
        region = (chrom, row["pos"] // 200000)
        if region in regions:
            return False
        seq = fasta.fetch(chrom, start, start + LENGTH).upper()
        offset = row["pos"] - 1 - start
        assert seq[offset] == row["ref"]
        if "N" in seq[offset - 2001:offset + 2002]:
            return False
        regions.add(region)
        chosen.append({k: row[k] for k in ("chrom", "pos", "ref", "alt")})
        chosen[-1].update(variant_id=f"{chrom}:{row['pos']}:{row['ref']}>{row['alt']}",
                         selection=reason, interval_start=start, interval_end=start + LENGTH,
                         reference_sequence_sha256=hashlib.sha256(seq.encode()).hexdigest())
        return True

    for scorer, feature in [("ATAC", 1), ("DNASE", 3), ("CHIP_TF", 4), ("CHIP_HISTONE", 5)]:
        ordered = frame.sort(pl.col("atlas_avi_feature_importance").list.get(feature), descending=True)
        count = 0
        for row in ordered.head(2000).iter_rows(named=True):
            if add(row, "high_global_avi_contribution_" + scorer):
                count += 1
            if count == 4:
                break
        assert count == 4
    for row in frame.sample(n=2000, seed=20260914, shuffle=True).iter_rows(named=True):
        add(row, "random_significant")
        if len(chosen) == 32:
            break
    assert len(chosen) == 32
    metadata_root = args.metadata
    catalog = json.loads((metadata_root / "scorers.json").read_text())
    tracks = []
    for scorer in SCORERS:
        meta = pd.read_csv(metadata_root / catalog[scorer]["track_file"], sep="\t", index_col=0)
        meta = meta.loc[meta["ontology_curie"].eq("EFO:0002067")]
        assert len(meta) and not meta[["name", "strand"]].duplicated().any()
        for index, row in meta.iterrows():
            tracks.append({"scorer": scorer, "track_index": int(index), "name": row["name"],
                           "strand": row["strand"], "ontology_curie": row["ontology_curie"],
                           "nonzero_mean": float(row["nonzero_mean"])})
    save(root / "input.json", {"variants": chosen, "tracks": tracks})
    pd.DataFrame(chosen).to_csv(root / "variants.tsv", sep="\t", index=False)
    save(root / "plan.json", {
        "purpose": "Numerical implementation validation, not biological validation or AVI computation",
        "source_variants": str(args.variants.resolve()), "source_sha256": sha(args.variants),
        "input_sha256": sha(root / "input.json"), "n_variants": len(chosen),
        "n_tracks_by_scorer": pd.DataFrame(tracks).groupby("scorer").size().to_dict(),
        "sequence_context_bp": LENGTH, "interval_rule": "128bp genomic bin center expanded to 1Mb, matching Atlas",
        "model_api_version": "ALL_FOLDS", "orientation": "forward",
        "aggregation": "log2(1 + sum(ALT)) - log2(1 + sum(REF))",
        "scorers": {k: {"head": v[0], "resolution": v[1], "width_bp": v[2]} for k, v in SCORERS.items()},
        "checkpoint_sha256": "8c1cde573ba9f462e8aa91fd9c6e13ea6bd004857c429932d6c64db386e13595",
        "pilot_criteria": {"raw_abs_tolerance": 0.02, "raw_relative_tolerance": 0.10,
                           "minimum_within_tolerance_fraction": 0.95, "pearson_if_dynamic_range_sufficient": 0.98,
                           "meaningful_effect_absolute_cutoff": 0.05, "minimum_meaningful_direction_agreement": 0.95},
        "criteria_note": "Predeclared screening criteria for this pilot; near-zero relative errors are unstable; report all errors and insufficient dynamic range explicitly."
    })
    print(json.dumps({"prepared_variants": len(chosen), "tracks": len(tracks)}), flush=True)


def load(root):
    plan = json.loads((root / "plan.json").read_text())
    assert sha(root / "input.json") == plan["input_sha256"]
    return plan, json.loads((root / "input.json").read_text())


def rows_from_anndata(a, scorer, variant, expected):
    assert a.n_obs == 1
    lookup = {(str(r["name"]), str(r["strand"])): i for i, (_, r) in enumerate(a.var.iterrows())}
    assert len(lookup) == len(a.var)
    rows = []
    for t in expected:
        i = lookup[(t["name"], t["strand"])]
        value = float(a.X[0, i])
        assert np.isfinite(value)
        rows.append({"variant_id": variant["variant_id"], "scorer": scorer,
                     "track_index": t["track_index"], "name": t["name"], "strand": t["strand"],
                     "score": value})
    return rows


def query(args):
    from alphagenome.atlas import atlas
    from alphagenome.data import genome
    from alphagenome.models import dna_client, variant_scorers
    import importlib.metadata

    plan, data = load(args.output)
    if os.environ.get("HTTPS_PROXY"):
        os.environ.setdefault("grpc_proxy", os.environ["HTTPS_PROXY"])
    key = args.api_key_file.read_text().strip()
    client = atlas.create(key, timeout=120) if args.source == "atlas" else dna_client.create(
        key, model_version=dna_client.ModelVersion.ALL_FOLDS, timeout=180)
    root = args.output / args.source
    root.mkdir(exist_ok=True)
    all_rows = []
    started = time.time()
    for i, v in enumerate(data["variants"]):
        dest = root / f"variant_{i:03d}.json"
        if dest.exists():
            saved = json.loads(dest.read_text())
            assert saved["input_sha256"] == plan["input_sha256"]
            all_rows.extend(saved["rows"])
            continue
        variant = genome.Variant("chr" + v["chrom"], v["pos"], v["ref"], v["alt"])
        interval = genome.Interval("chr" + v["chrom"], v["interval_start"], v["interval_end"])
        begin = time.monotonic()
        if args.source == "atlas":
            result = client.query_variant(variant, requested_scorers=list(SCORERS), ontology_terms=["EFO:0002067"])
        else:
            raw = client.score_variant(interval, variant, variant_scorers=[variant_scorers.RECOMMENDED_VARIANT_SCORERS[k] for k in SCORERS])
            result = {a.uns["variant_scorer"].requested_output.name: a for a in raw}
        rows = []
        for scorer in SCORERS:
            expected = [t for t in data["tracks"] if t["scorer"] == scorer]
            rows.extend(rows_from_anndata(result[scorer], scorer, v, expected))
            if i == 0:
                result[scorer].var.to_csv(root / f"{scorer}_metadata.tsv", sep="\t")
        save(dest, {"input_sha256": plan["input_sha256"], "rows": rows, "seconds": time.monotonic()-begin})
        all_rows.extend(rows)
        print(f"{args.source} {i+1}/{len(data['variants'])} {time.monotonic()-begin:.2f}s", flush=True)
        time.sleep(0.25)
    pd.DataFrame(all_rows).to_csv(root / "scores.tsv", sep="\t", index=False)
    save(root / "complete.json", {"input_sha256": plan["input_sha256"], "rows": len(all_rows),
                                  "variants": len(data["variants"]), "started_at": started, "finished_at": time.time(),
                                  "alphagenome_version": importlib.metadata.version("alphagenome"),
                                  "model_version": "ALL_FOLDS" if args.source == "model_api" else "server_dataset_version_not_exposed",
                                  "scores_sha256": sha(root / "scores.tsv")})


def run_local(args):
    import importlib.metadata
    import warnings
    from pyfaidx import Fasta
    import torch
    from alphagenome_pytorch import AlphaGenome
    from alphagenome_pytorch.config import DtypePolicy

    plan, data = load(args.output)
    assert sha(args.checkpoint) == plan["checkpoint_sha256"]
    records = json.loads(args.track_metadata.read_text())
    for t in data["tracks"]:
        match = [r for r in records if r["output_type"] == t["scorer"] and r["local_index"] == t["track_index"]]
        assert len(match) == 1 and match[0]["name"] == t["name"] and match[0]["strand"] == t["strand"], t
    root = args.output / "local"
    root.mkdir(exist_ok=True)
    torch.set_num_threads(4)
    start_load = time.monotonic()
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*missing track_means.*")
        model = AlphaGenome.from_pretrained(args.checkpoint, dtype_policy=DtypePolicy.mixed_precision(), device="cuda").eval()
    model.requires_grad_(False)
    model_seconds = time.monotonic() - start_load
    for scorer, (head, _, _) in SCORERS.items():
        indices = [t["track_index"] for t in data["tracks"] if t["scorer"] == scorer]
        means = [b for n,b in model.heads[head].named_buffers() if "track_means" in n]
        assert means
        for b in means:
            assert torch.isfinite(b[0, indices]).all() and (b[0, indices] > 0).all()
    fasta = Fasta(str(args.fasta), as_raw=True, sequence_always_upper=True, rebuild=False)
    lut = np.zeros((256, 4), dtype=np.float32)
    for i, base in enumerate(b"ACGT"):
        lut[base, i] = 1
    all_rows, timings = [], []
    for i, v in enumerate(data["variants"]):
        dest = root / f"variant_{i:03d}.json"
        if dest.exists():
            old = json.loads(dest.read_text())
            assert old["input_sha256"] == plan["input_sha256"]
            all_rows.extend(old["rows"])
            timings.append(old["seconds"])
            continue
        begin = time.monotonic()
        sequence = str(fasta["chr" + v["chrom"]][v["interval_start"]:v["interval_end"]])
        assert hashlib.sha256(sequence.encode()).hexdigest() == v["reference_sequence_sha256"]
        offset = v["pos"] - 1 - v["interval_start"]
        assert sequence[offset] == v["ref"] and len(sequence) == LENGTH
        encoded = lut[np.frombuffer(sequence.encode(), dtype=np.uint8)]
        summaries = {}
        for allele, base in [("ref", v["ref"]), ("alt", v["alt"])]:
            encoded[offset] = lut[ord(base)]
            x = torch.from_numpy(encoded).unsqueeze(0).cuda()
            with torch.inference_mode():
                pred = model.predict(x, organism_index=0, heads=tuple(s[0] for s in SCORERS.values()),
                                     resolutions=(1,128), channels_last=True)
                for scorer, (head, res, width) in SCORERS.items():
                    tracks = [t for t in data["tracks"] if t["scorer"] == scorer]
                    indices = [t["track_index"] for t in tracks]
                    lo, hi = bounds(offset, res, width)
                    y = pred[head][res][0, lo:hi, :][:, indices].float()
                    assert torch.isfinite(y).all() and (y >= 0).all()
                    summaries[(allele, scorer)] = y.sum(0).cpu().numpy()
                del pred, x
            torch.cuda.synchronize()
        rows = []
        for scorer in SCORERS:
            tracks = [t for t in data["tracks"] if t["scorer"] == scorer]
            ref, alt = summaries[("ref",scorer)], summaries[("alt",scorer)]
            scores = np.log2(1 + alt) - np.log2(1 + ref)
            for j, t in enumerate(tracks):
                rows.append({"variant_id": v["variant_id"], "scorer": scorer,
                             "track_index": t["track_index"], "name": t["name"], "strand": t["strand"],
                             "score": float(scores[j]), "ref_sum": float(ref[j]), "alt_sum": float(alt[j])})
        elapsed = time.monotonic() - begin
        save(dest, {"input_sha256": plan["input_sha256"], "rows": rows, "seconds": elapsed})
        all_rows.extend(rows)
        timings.append(elapsed)
        print(f"local {i+1}/{len(data['variants'])} {elapsed:.2f}s", flush=True)
    pd.DataFrame(all_rows).to_csv(root / "scores.tsv", sep="\t", index=False)
    save(root / "complete.json", {"input_sha256": plan["input_sha256"], "rows": len(all_rows),
                                  "variants": len(data["variants"]), "seconds_per_variant": timings,
                                  "median_seconds_excluding_first": float(np.median(timings[1:])),
                                  "model_load_seconds": model_seconds, "gpu": torch.cuda.get_device_name(),
                                  "peak_gpu_memory_gb": torch.cuda.max_memory_allocated()/1e9,
                                  "pytorch_version": torch.__version__,
                                  "alphagenome_pytorch_version": importlib.metadata.version("alphagenome-pytorch"),
                                  "checkpoint_sha256": sha(args.checkpoint), "scores_sha256": sha(root / "scores.tsv")})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["prepare", "query", "local"])
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--variants", type=Path)
    p.add_argument("--fasta", type=Path)
    p.add_argument("--metadata", type=Path)
    p.add_argument("--api-key-file", type=Path)
    p.add_argument("--source", choices=["atlas", "model_api"])
    p.add_argument("--checkpoint", type=Path)
    p.add_argument("--track-metadata", type=Path)
    args = p.parse_args()
    {"prepare": prepare, "query": query, "local": run_local}[args.mode](args)


if __name__ == "__main__":
    main()
