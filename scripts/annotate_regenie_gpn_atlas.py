#!/usr/bin/env python3
"""Allele-aware, resumable REGENIE annotation from published hg38 SNV scores.

Raw association fields remain strings. Model queries contain variant keys only.
Run --help for the preparation, union, GPN-Star and Atlas stages.
"""

import argparse
import hashlib
import json
import os
import re
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl


KEYS = ["chrom", "pos", "ref", "alt"]
MODELS = {"P": "p243", "M": "m447", "V": "v100"}
REQUIRED = {"CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "A1FREQ", "TEST"}
PANEL = Path(__file__).resolve().parents[1] / "hpc/blood_finemap_compare_29/traits_29.tsv"


def write_json(path, value):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    tmp.replace(path)


def identity(path):
    path = Path(path).resolve()
    stat = path.stat()
    return {"path": str(path), "bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def checkpoint(directory, config):
    """Only resume artifacts with the same inputs, parameters and program."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    config = dict(config, script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    path = directory / "config.json"
    if path.exists():
        if json.loads(path.read_text()) != config:
            raise ValueError(f"Configuration changed; use a new output directory: {directory}")
    elif any(directory.iterdir()):
        raise ValueError(f"Unidentified existing output directory: {directory}")
    else:
        write_json(path, config)
    return directory


def save_parquet(frame, path):
    path = Path(path)
    tmp = path.with_suffix(".tmp.parquet")
    frame.write_parquet(tmp, compression="zstd")
    tmp.replace(path)


class Reference:
    """Vectorized FASTA lookup using its existing samtools .fai index."""

    def __init__(self, fasta):
        self.data = np.memmap(fasta, dtype="S1", mode="r")
        self.index = {}
        for line in Path(str(fasta) + ".fai").read_text().splitlines():
            name, length, offset, bases, width = line.split()[:5]
            self.index[name.removeprefix("chr")] = tuple(map(int, (length, offset, bases, width)))

    def bases(self, chrom, pos):
        result = np.full(len(pos), "", dtype="U1")
        for contig in np.unique(chrom):
            if contig not in self.index:
                continue
            length, offset, bases, width = self.index[contig]
            use = np.where((chrom == contig) & (pos >= 1) & (pos <= length))[0]
            zero = pos[use] - 1
            indexes = offset + (zero // bases) * width + zero % bases
            result[use] = np.char.upper(self.data[indexes].astype("U1"))
        return result


def normalize(frame, reference, maf):
    """No strand inference, p-value filter, MHC exclusion, or N replacement."""
    chrom = (frame.CHROM.str.replace(r"^chr", "", regex=True)
             .replace({"23": "X", "24": "Y"}).to_numpy(dtype=str))
    raw_pos = pd.to_numeric(frame.GENPOS, errors="coerce").to_numpy(dtype=float)
    valid_pos = np.isfinite(raw_pos) & (raw_pos >= 1) & (raw_pos < 1e10)
    valid_pos &= raw_pos == np.floor(raw_pos)
    pos = np.where(valid_pos, raw_pos, 0).astype(np.int64)
    a0 = frame.ALLELE0.str.upper().to_numpy(dtype=str)
    a1 = frame.ALLELE1.str.upper().to_numpy(dtype=str)
    freq = pd.to_numeric(frame.A1FREQ, errors="coerce").to_numpy(dtype=float)
    af_ok = np.isfinite(freq) & (freq >= 0) & (freq <= 1)
    common = af_ok & (np.minimum(freq, 1 - freq) >= maf)
    snv = np.isin(a0, list("ACGT")) & np.isin(a1, list("ACGT")) & (a0 != a1)
    ref = reference.bases(chrom, pos)
    match0, match1 = a0 == ref, a1 == ref
    status = np.full(len(frame), "ready", dtype=object)
    # Reverse order means more fundamental eligibility failures take precedence.
    status[~(match0 | match1)] = "reference_mismatch"
    status[~np.isin(ref, list("ACGT"))] = "reference_unavailable"
    status[~snv] = "unsupported_non_snv"
    status[~common] = "below_maf_threshold"
    status[~af_ok] = "invalid_frequency"
    status[frame.TEST.to_numpy() != "ADD"] = "non_additive_test"
    status[~valid_pos] = "invalid_position"
    status[~np.isin(chrom, [str(i) for i in range(1, 23)] + ["X", "Y"])] = "unsupported_contig"
    ready = status == "ready"
    result = pl.from_pandas(frame).with_columns(
        pl.Series("chrom", chrom), pl.Series("pos", pos),
        pl.Series("ref", np.where(ready, ref, "")),
        pl.Series("alt", np.where(ready, np.where(match0, a1, a0), "")),
        pl.Series("annotation_status", status.tolist(), dtype=pl.String),
        pl.Series("common_by_frequency", common),
        pl.Series("is_snv", snv),
        pl.Series("effect_allele_is_alt", np.where(ready, match0, False)),
    )
    return result.with_columns(
        pl.when(pl.col("annotation_status") == "ready")
        .then(pl.concat_str(KEYS, separator=":"))
        .otherwise(None).alias("variant_key"),
        pl.when(pl.col("annotation_status") == "ready")
        .then(pl.col("effect_allele_is_alt")).otherwise(None).alias("effect_allele_is_alt"),
    )


def read_manifest(path, partial=False):
    manifest = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if not {"trait", "source_file"} <= set(manifest.columns):
        raise ValueError("Manifest must contain trait and source_file")
    expected = set(pd.read_csv(PANEL, sep="\t").trait)
    actual = set(manifest.trait)
    if manifest.source_file.eq("").any():
        raise ValueError(f"Missing REGENIE paths for: {list(manifest.loc[manifest.source_file.eq(''), 'trait'])}")
    if manifest.trait.duplicated().any() or not actual <= expected:
        raise ValueError("Duplicate or unrecognized blood traits in manifest")
    if not partial and actual != expected:
        raise ValueError(f"Complete 29-trait REGENIE panel required; missing {sorted(expected - actual)}")
    if manifest.source_file.duplicated().any():
        raise ValueError("One source file was assigned to multiple traits")
    for source in manifest.source_file:
        if not Path(source).is_file():
            raise FileNotFoundError(source)
    return manifest


def prepare(args):
    manifest = read_manifest(args.manifest, args.allow_partial)
    ref = Reference(args.fasta)
    for row in manifest.itertuples(index=False):
        config = {"source": identity(row.source_file), "fasta": identity(args.fasta),
                  "fai": identity(str(args.fasta) + ".fai"), "trait": row.trait,
                  "maf": args.maf, "limit_rows": args.limit_rows,
                  "chunksize": args.chunksize, "build": "hg38"}
        out = checkpoint(Path(args.output) / "prepared" / row.trait, config)
        done = out / "complete.json"
        if done.exists():
            print(f"Already prepared: {row.trait}", flush=True)
            continue
        counts, total = Counter(), 0
        reader = pd.read_csv(row.source_file, sep=r"\s+", dtype=str,
                             keep_default_na=False, chunksize=args.chunksize,
                             nrows=args.limit_rows)
        for number, frame in enumerate(reader):
            if not REQUIRED <= set(frame.columns):
                raise ValueError(f"Not a supported REGENIE table: {row.source_file}")
            reserved = set(KEYS + ["trait", "source_row", "variant_key", "annotation_status",
                                  "common_by_frequency", "is_snv", "effect_allele_is_alt"])
            if reserved & set(frame.columns):
                raise ValueError("Input uses reserved annotation column names")
            frame["source_row"] = np.arange(total + 1, total + len(frame) + 1)
            frame["trait"] = row.trait
            normalized = normalize(frame, ref, args.maf)
            counts.update(normalized["annotation_status"].to_list())
            save_parquet(normalized, out / f"part-{number:06d}.parquet")
            total += len(frame)
        if total == 0:
            raise ValueError(f"Empty source: {row.source_file}")
        if identity(row.source_file) != config["source"]:
            raise ValueError("Source changed while reading")
        write_json(done, {"rows": total, "statuses": dict(counts),
                          "limited_input": args.limit_rows is not None,
                          "parts": number + 1, "config_sha256": digest(config)})
        print(f"Prepared {row.trait}: {total} rows; {dict(counts)}", flush=True)


def union(args):
    manifest = read_manifest(args.manifest, args.allow_partial)
    paths, provenance = [], []
    for trait in manifest.trait:
        directory = Path(args.output) / "prepared" / trait
        done = json.loads((directory / "complete.json").read_text())
        config = json.loads((directory / "config.json").read_text())
        source = manifest.loc[manifest.trait == trait, "source_file"].iloc[0]
        if config["source"] != identity(source):
            raise ValueError(f"Prepared source does not match manifest: {trait}")
        if done["limited_input"] and not args.allow_partial:
            raise ValueError("Limited smoke-test inputs cannot form a full-panel union")
        provenance.append({"trait": trait, "config": config, "completion": done})
        paths.extend(str(directory / f"part-{i:06d}.parquet") for i in range(done["parts"]))
    comparability = {digest({k: item["config"][k] for k in ["maf", "fasta", "fai", "build", "limit_rows"]})
                     for item in provenance}
    if len(comparability) != 1:
        raise ValueError("Trait preparations use different reference builds or inclusion settings")
    out = checkpoint(Path(args.output) / "variants", {"inputs": provenance})
    variants = pl.scan_parquet(paths).filter(pl.col("annotation_status") == "ready").select(KEYS)
    counts = {}
    # Partition once before deduplication to avoid rescanning all trait tables 24 times.
    combined = out / "union.parquet"
    if not combined.exists():
        tmp = out / "union.tmp.parquet"
        variants.unique().sort(KEYS).sink_parquet(tmp, compression="zstd")
        tmp.replace(combined)
    for chrom in [str(i) for i in range(1, 23)] + ["X", "Y"]:
        frame = pl.scan_parquet(combined).filter(pl.col("chrom") == chrom).collect(engine="streaming")
        if frame.height:
            save_parquet(frame, out / f"chr{chrom}.parquet")
        counts[chrom] = frame.height
    write_json(out / "complete.json", {"traits": list(manifest.trait), "counts": counts,
                                       "unique_variants": sum(counts.values()),
                                       "partial_panel": args.allow_partial})
    print(json.dumps(counts), flush=True)


def gpn(args):
    variants = pl.read_parquet(args.variants)
    if variants.unique(KEYS).height != variants.height:
        raise ValueError("Variant input is not unique")
    out = checkpoint(args.output, {"variants": identity(args.variants),
                                  "revision": args.revision, "score_root": args.score_root,
                                  "models": args.models})
    for model in args.models:
        for chrom in variants["chrom"].unique().sort():
            dest = out / f"gpn_{model}_chr{chrom}.parquet"
            if dest.exists():
                continue
            query = variants.filter(pl.col("chrom") == chrom)
            root = args.score_root or (
                f"hf://datasets/songlab/gpn-star-scores@{args.revision}/data"
            )
            uri = f"{root}/gpn-star-hg38-{MODELS[model]}-200m/llr/llr_chr{chrom}.parquet"
            scores = pl.scan_parquet(uri).filter(pl.col("pos").is_in(query["pos"].implode()))
            cols = ["llr_calibrated", "abs_llr_calibrated"]
            scores = scores.select(KEYS + cols).collect(engine="streaming")
            if scores.unique(KEYS).height != scores.height:
                raise ValueError("Duplicate GPN source keys")
            if any(scores[c].is_nan().any() or scores[c].is_infinite().any() for c in cols):
                raise ValueError("Nonfinite GPN scores")
            joined = query.join(scores, on=KEYS, how="left", validate="1:1").rename(
                {c: f"gpn_{model}_{c}" for c in cols}
            ).with_columns(
                pl.when(pl.col(f"gpn_{model}_llr_calibrated").is_not_null()
                        & pl.col(f"gpn_{model}_abs_llr_calibrated").is_not_null())
                .then(pl.lit("matched")).otherwise(pl.lit("not_in_resource"))
                .alias(f"gpn_{model}_status")
            )
            save_parquet(joined, dest)
            write_json(dest.with_suffix(".json"), {"source": uri, "rows": joined.height,
                       "matched": joined[f"gpn_{model}_llr_calibrated"].count()})
            print(f"GPN-{model} chr{chrom}: {joined.height} variants", flush=True)


def atlas_client(args):
    try:
        from alphagenome.atlas import atlas as api
    except ImportError as error:
        raise RuntimeError("Install the optional pinned client in requirements-gpn-atlas-api.txt") from error
    key = Path(args.api_key_file).read_text().strip() if args.api_key_file else os.environ.get(args.api_key_env)
    if not key:
        raise ValueError(f"Missing Atlas key; set {args.api_key_env} or --api-key-file")
    return api.create(key, timeout=args.connect_timeout)


def tabix_scores(args):
    """Read downloaded Atlas SNV tables without any model/API credential.

    AVI's first six columns follow the official Ensembl AVI plugin. Other
    tables require their own explicit header/schema; no score names are guessed.
    """
    import pysam

    resource = identity(args.resource)
    index_path = args.index or str(args.resource) + ".tbi"
    index_id = identity(index_path)
    variants = pl.read_parquet(args.variants).select(KEYS).sort(KEYS)
    if variants.unique(KEYS).height != variants.height:
        raise ValueError("Variant input is not unique")
    out = checkpoint(args.output, {"variants": identity(args.variants),
                                  "resource": resource, "index": index_id,
                                  "kind": args.kind, "columns": args.columns,
                                  "window_bp": args.window_bp})
    tb = pysam.TabixFile(args.resource, index=index_path)
    columns = args.columns
    if columns is None:
        for line in reversed(tb.header):
            fields = line.lstrip("#").split("\t")
            if len(fields) >= 5 and fields[0].lower() in {"chrom", "chr", "chromosome"}:
                columns = fields
                break
    if columns is None and args.kind == "avi":
        columns = ["chrom", "pos", "ref", "alt", "raw_score", "phred"]
    if columns is None or len(columns) < 5:
        raise ValueError("Resource requires an explicit --columns schema or a valid header")
    if (columns[0].lower() not in {"chrom", "chr", "chromosome"}
            or columns[1].lower() not in {"pos", "position", "start"}
            or [c.lower() for c in columns[2:4]] != ["ref", "alt"]):
        raise ValueError("Only one-based SNV tables beginning CHROM POS REF ALT are supported")
    if len(set(columns)) != len(columns):
        raise ValueError("Duplicate resource column names")
    prefix = f"atlas_{args.kind}"
    # Windowed queries avoid millions of independent Tabix seeks for dense input.
    for chrom in variants["chrom"].unique().sort():
        dest = out / f"{prefix}_chr{chrom}.parquet"
        if dest.exists():
            continue
        query = variants.filter(pl.col("chrom") == chrom)
        wanted = set(query.iter_rows())
        contig = chrom if chrom in tb.contigs else f"chr{chrom}"
        rows = {}
        if contig in tb.contigs:
            positions = query["pos"].to_numpy()
            for window in np.unique((positions - 1) // args.window_bp):
                lo = int(window) * args.window_bp
                hi = lo + args.window_bp
                for line in tb.fetch(contig, lo, hi):
                    fields = line.split("\t")
                    if len(fields) != len(columns):
                        raise ValueError("Resource row length differs from declared schema")
                    key = (fields[0].removeprefix("chr"), int(fields[1]), fields[2], fields[3])
                    if key not in wanted:
                        continue
                    if key in rows:
                        raise ValueError(f"Duplicate Atlas resource key: {key}")
                    rows[key] = fields[4:]
        if rows:
            data = [list(key) + values for key, values in rows.items()]
            schema = dict(zip(KEYS, [pl.String, pl.Int64, pl.String, pl.String]))
            schema.update({f"{prefix}_{name}": pl.String for name in columns[4:]})
            scores = pl.DataFrame(data, schema=schema, orient="row")
            if args.kind == "avi":
                required = {f"{prefix}_raw_score", f"{prefix}_phred"}
                if not required <= set(scores.columns):
                    raise ValueError("AVI header must identify raw_score and phred")
                scores = scores.with_columns(pl.col(c).cast(pl.Float64) for c in sorted(required))
                for c in required:
                    if not scores[c].is_finite().all():
                        raise ValueError("Nonfinite AVI score")
            scores = scores.with_columns(pl.lit("matched").alias(f"{prefix}_status"))
            joined = query.join(scores, on=KEYS, how="left", validate="1:1")
        else:
            joined = query.with_columns(
                *[pl.lit(None, dtype=pl.String).alias(f"{prefix}_{c}") for c in columns[4:]],
                pl.lit(None, dtype=pl.String).alias(f"{prefix}_status"))
        joined = joined.with_columns(pl.col(f"{prefix}_status").fill_null("not_in_resource"))
        if args.kind == "avi":
            joined = joined.with_columns(pl.col(f"{prefix}_{c}").cast(pl.Float64)
                                         for c in ["raw_score", "phred"])
        save_parquet(joined, dest)
        write_json(dest.with_suffix(".json"), {"rows": query.height, "matched": len(rows),
                                              "columns": columns, "source": resource})
        print(f"Atlas {args.kind} chr{chrom}: {len(rows)}/{query.height} matched", flush=True)
    tb.close()


def join_tabix(args):
    files = [p for folder in args.scores for p in sorted(Path(folder).rglob("atlas_*_chr*.parquet"))]
    if not files:
        raise ValueError("No completed static Atlas annotations")
    # Combine shards within a resource before joining different resources.
    groups = {}
    for path in files:
        groups.setdefault(path.name.split("_chr")[0], []).append(path)
    scores = None
    for paths in groups.values():
        current = pl.read_parquet(paths)
        if current.unique(KEYS).height != current.height:
            raise ValueError("Duplicate keys within a static Atlas score set")
        scores = current if scores is None else scores.join(current, on=KEYS, how="full", coalesce=True, validate="1:1")
    if not (Path(args.prepared) / "complete.json").exists():
        raise ValueError("Input association table is incomplete")
    out = checkpoint(args.output, {"prepared": identity(Path(args.prepared) / "config.json"),
                                  "scores": [identity(p) for p in files]})
    counts = Counter()
    for source in sorted(Path(args.prepared).glob("part-*.parquet")):
        frame = pl.read_parquet(source)
        joined = frame.join(scores, on=KEYS, how="left", validate="m:1", maintain_order="left")
        if joined.height != frame.height:
            raise ValueError("Static Atlas join changed association row count")
        for column in [c for c in scores.columns if c.endswith("_status")]:
            joined = joined.with_columns(pl.col(column).fill_null(
                pl.when(pl.col("annotation_status") == "ready").then(pl.lit("not_queried"))
                .otherwise(pl.col("annotation_status"))))
            counts.update({f"{column}:{k}": n for k, n in joined.group_by(column).len().iter_rows()})
        counts["rows"] += joined.height
        save_parquet(joined, out / source.name)
    write_json(out / "complete.json", dict(counts))


def metadata(args):
    client = atlas_client(args)
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    catalog = {}
    for name, item in client.scorer_metadata().items():
        file_id = hashlib.sha256(name.encode()).hexdigest()[:16]
        tracks = item.track_metadata.copy().astype(str)
        tracks.to_csv(out / f"{file_id}.tracks.tsv", sep="\t", index=True)
        catalog[name] = {"is_signed": item.is_signed, "track_file": f"{file_id}.tracks.tsv",
                         "n_tracks": len(tracks)}
    write_json(out / "scorers.json", catalog)
    print(json.dumps(catalog, indent=2))


def nullable_score_vector(values):
    """Retain unavailable provider values as nulls with exact offset/reason."""
    vector, missing = [], {}
    for offset, value in enumerate(values):
        value = float(value)
        if np.isfinite(value):
            vector.append(value)
        else:
            vector.append(None)
            missing[str(offset)] = (
                "nan" if np.isnan(value) else "positive_infinity" if value > 0 else "negative_infinity"
            )
    return vector, json.dumps(missing, sort_keys=True)


def atlas(args):
    from alphagenome.data import genome
    client = atlas_client(args)
    catalog = client.scorer_metadata()
    if not set(args.scorers) <= set(catalog):
        raise ValueError(f"Unknown scorer; available: {list(catalog)}")
    variants = pl.read_parquet(args.variants).sort(KEYS)
    if variants.unique(KEYS).height != variants.height:
        raise ValueError("Variant input is not unique")
    out = checkpoint(args.output, {"variants": identity(args.variants),
                                  "scorers": args.scorers, "ontology": args.ontology,
                                  "batch_size": args.batch_size})
    run_metadata = {"retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
                    "server_dataset_version": "not exposed by current client",
                    "scorers": {name: {"is_signed": catalog[name].is_signed,
                               "tracks": catalog[name].track_metadata.astype(str).to_dict("records")}
                                for name in args.scorers}}
    metadata_path = out / "scorer_metadata.json"
    if metadata_path.exists():
        previous = json.loads(metadata_path.read_text())
        if previous["scorers"] != run_metadata["scorers"]:
            raise ValueError("Atlas scorer metadata changed; use a new run directory")
    else:
        write_json(metadata_path, run_metadata)
    for name in args.scorers:
        code = hashlib.sha256(name.encode()).hexdigest()[:16]
        catalog[name].track_metadata.astype(str).to_csv(out / f"{code}.tracks.tsv", sep="\t")
    for number, batch in enumerate(variants.iter_slices(args.batch_size)):
        dest = out / f"batch-{number:06d}.parquet"
        if dest.exists():
            continue
        query = [genome.Variant(chromosome=f"chr{r['chrom']}", position=r["pos"],
                                reference_bases=r["ref"], alternate_bases=r["alt"])
                 for r in batch.iter_rows(named=True)]
        # The API returns completed requests in arbitrary order: join by alleles.
        response = client.query_variants(query, requested_scorers=args.scorers,
                                         ontology_terms=args.ontology,
                                         max_workers=args.workers, progress_bar=False)
        rows = []
        expected = set(batch.iter_rows())
        for scorer, adata in response.items():
            if scorer not in args.scorers:
                raise ValueError(f"Unexpected Atlas scorer {scorer}")
            values = np.asarray(adata.X)
            quantiles = np.asarray(adata.layers["quantiles"]) if "quantiles" in adata.layers else None
            for i, (_, obs) in enumerate(adata.obs.iterrows()):
                variant = obs["variant"]
                key = (variant.chromosome.removeprefix("chr"), variant.position,
                       variant.reference_bases, variant.alternate_bases)
                if key not in expected:
                    raise ValueError("Atlas returned an unrequested variant")
                score_values, score_missing = nullable_score_vector(values[i])
                quantile_values, quantile_missing = (
                    nullable_score_vector(quantiles[i]) if quantiles is not None else (None, "{}")
                )
                rows.append(dict(zip(KEYS, key), scorer=scorer,
                                 scores=score_values, quantiles=quantile_values,
                                 score_missing=score_missing, quantile_missing=quantile_missing,
                                 observation_metadata=json.dumps(
                                     {k: str(v) for k, v in obs.items() if k != "variant"}),
                                 track_metadata=json.dumps(adata.var.astype(str).to_dict("records")),
                                 is_signed=catalog[scorer].is_signed))
        if not rows:
            raise ValueError("Atlas returned no scores; no completion marker was written")
        result = pl.DataFrame(rows).with_columns(
            pl.col("scores").cast(pl.List(pl.Float64)),
            pl.col("quantiles").cast(pl.List(pl.Float64)),
        )
        # Missing variants/scorers remain explicit, never represented by zero.
        requested = batch.join(pl.DataFrame({"scorer": args.scorers}), how="cross")
        coverage = requested.join(result.select(KEYS + ["scorer"]).unique().with_columns(
            pl.lit(True).alias("returned")), on=KEYS + ["scorer"], how="left")
        save_parquet(coverage, out / f"coverage-{number:06d}.parquet")
        save_parquet(result, dest)
        print(f"Atlas batch {number}: {batch.height} variants, {result.height} observations", flush=True)
    write_json(out / "complete.json", {"queried_variants": variants.height,
                                       "scorers": args.scorers,
                                       "coverage_files": "coverage-*.parquet",
                                       "note": "Completed requests; inspect coverage for absent scores"})


def join_gpn(args):
    """Keep every prepared source row; add unique variant scores without row inflation."""
    scores = None
    for model in args.models:
        files = sorted(Path(args.scores).rglob(f"gpn_{model}_chr*.parquet"))
        if not files:
            raise ValueError(f"No scores for GPN-{model}")
        current = pl.read_parquet(files)
        if current.unique(KEYS).height != current.height:
            raise ValueError("Duplicate score keys")
        scores = current if scores is None else scores.join(current, on=KEYS, how="full", coalesce=True, validate="1:1")
    sources = sorted(Path(args.prepared).glob("part-*.parquet"))
    if not (Path(args.prepared) / "complete.json").exists():
        raise ValueError("Preparation is incomplete")
    out = checkpoint(args.output, {"prepared": identity(Path(args.prepared) / "config.json"),
                                  "scores": [identity(p) for p in sorted(Path(args.scores).rglob("gpn_*_chr*.parquet"))],
                                  "models": args.models})
    counts = Counter()
    for source in sources:
        frame = pl.read_parquet(source)
        joined = frame.join(scores, on=KEYS, how="left", validate="m:1", maintain_order="left")
        if frame.height != joined.height:
            raise ValueError("Join changed association row count")
        for model in args.models:
            column = f"gpn_{model}_status"
            joined = joined.with_columns(pl.col(column).fill_null(
                pl.when(pl.col("annotation_status") == "ready").then(pl.lit("not_queried"))
                .otherwise(pl.col("annotation_status"))))
            counts.update({f"{model}:{k}": n for k, n in joined.group_by(column).len().iter_rows()})
        counts["rows"] += joined.height
        save_parquet(joined, out / source.name)
    write_json(out / "complete.json", dict(counts))


def join_atlas(args):
    """Attach nested Atlas observations without multiplying association rows."""
    files = [p for folder in args.atlas_scores for p in sorted(Path(folder).glob("batch-*.parquet"))]
    if not files:
        raise ValueError("No completed Atlas score batches")
    if not (Path(args.prepared) / "complete.json").exists():
        raise ValueError("Input association table is incomplete")
    raw = pl.concat([pl.read_parquet(path) for path in files], how="diagonal_relaxed")
    nested = raw.group_by(KEYS).agg(pl.struct(pl.exclude(KEYS)).alias("atlas_annotations"))
    out = checkpoint(args.output, {"prepared": identity(Path(args.prepared) / "config.json"),
                                  "atlas_files": [identity(p) for p in files]})
    counts = Counter()
    for source in sorted(Path(args.prepared).glob("part-*.parquet")):
        frame = pl.read_parquet(source)
        joined = frame.join(nested, on=KEYS, how="left", validate="m:1", maintain_order="left")
        joined = joined.with_columns(
            pl.when(pl.col("annotation_status") != "ready").then(pl.col("annotation_status"))
            .when(pl.col("atlas_annotations").is_not_null()).then(pl.lit("scores_returned"))
            .otherwise(pl.lit("no_returned_scores")).alias("atlas_status")
        )
        if joined.height != frame.height:
            raise ValueError("Atlas join changed association row count")
        counts.update({k: n for k, n in joined.group_by("atlas_status").len().iter_rows()})
        save_parquet(joined, out / source.name)
    write_json(out / "complete.json", dict(counts))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for name, fn in [("prepare", prepare), ("union", union), ("gpn", gpn),
                     ("atlas-metadata", metadata), ("atlas", atlas), ("join-gpn", join_gpn),
                     ("join-atlas", join_atlas), ("tabix", tabix_scores), ("join-tabix", join_tabix)]:
        p = sub.add_parser(name)
        p.set_defaults(func=fn)
        p.add_argument("--output", required=True)
        if name in {"prepare", "union"}:
            p.add_argument("--manifest", required=True)
            p.add_argument("--allow-partial", action="store_true", help="Explicit partial-panel/smoke run")
        if name == "prepare":
            p.add_argument("--fasta", required=True)
            p.add_argument("--maf", type=float, default=0.01)
            p.add_argument("--chunksize", type=int, default=200000)
            p.add_argument("--limit-rows", type=int)
        if name in {"gpn", "atlas", "tabix"}:
            p.add_argument("--variants", required=True)
        if name == "gpn":
            p.add_argument("--revision", required=True, help="Immutable Hugging Face dataset commit")
            p.add_argument("--score-root", help="Local directory containing model score directories")
        if name in {"gpn", "join-gpn"}:
            p.add_argument("--models", nargs="+", choices=list(MODELS), default=list(MODELS))
        if name.startswith("atlas"):
            p.add_argument("--api-key-file")
            p.add_argument("--api-key-env", default="ALPHAGENOME_API_KEY")
            p.add_argument("--connect-timeout", type=float, default=30,
                           help="Seconds to establish the Atlas connection")
        if name == "atlas":
            p.add_argument("--scorers", nargs="+", required=True, help="Exact names from atlas-metadata")
            p.add_argument("--ontology", nargs="+", help="Exact ontology CURIEs from scorer track metadata")
            p.add_argument("--batch-size", type=int, default=100)
            p.add_argument("--workers", type=int, default=4)
        if name == "join-gpn":
            p.add_argument("--prepared", required=True)
            p.add_argument("--scores", required=True)
        if name == "join-atlas":
            p.add_argument("--prepared", required=True, help="Prepared or GPN-annotated trait directory")
            p.add_argument("--atlas-scores", nargs="+", required=True)
        if name == "tabix":
            p.add_argument("--resource", required=True, help="Downloaded bgzip Atlas TSV")
            p.add_argument("--index", help="Tabix index (default RESOURCE.tbi); supports .csi")
            p.add_argument("--kind", choices=["avi", "splicing", "feature_importance"], required=True)
            p.add_argument("--columns", nargs="+", help="Verified full TSV schema if no header")
            p.add_argument("--window-bp", type=int, default=10000)
        if name == "join-tabix":
            p.add_argument("--prepared", required=True)
            p.add_argument("--scores", nargs="+", required=True)
    args = parser.parse_args()
    for option in ("chunksize", "limit_rows", "batch_size", "workers", "window_bp", "connect_timeout"):
        value = getattr(args, option, None)
        if value is not None and value <= 0:
            parser.error(f"--{option.replace('_', '-')} must be positive")
    if getattr(args, "maf", 0.01) < 0 or getattr(args, "maf", 0.01) > 0.5:
        parser.error("MAF must lie in [0, 0.5]")
    if args.command == "prepare" and args.limit_rows is not None and not args.allow_partial:
        parser.error("--limit-rows requires --allow-partial")
    if args.command == "gpn" and not re.fullmatch(r"[a-f0-9]{40}", args.revision):
        parser.error("Use a full immutable 40-character dataset revision")
    args.func(args)


if __name__ == "__main__":
    main()
