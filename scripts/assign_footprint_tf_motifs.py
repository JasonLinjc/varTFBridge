#!/usr/bin/env python
"""Assign motif-supported TFs to FOODIE footprints.

Footprints are scanned with configurable flanking sequence, but a motif is
accepted only when its center falls within the original footprint. The best
FIMO p-value defines the primary TF. Distinct TF motifs within a configurable
p-value fold of the best hit are retained to expose motif-family ambiguity.
"""

import argparse
import concurrent.futures
import gzip
import json
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pyfaidx


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--footprints", required=True, help="FOODIE footprint BED/TSV")
    parser.add_argument("--cell", required=True, help="Cell-line label")
    parser.add_argument("--reference", required=True, help="Reference FASTA")
    parser.add_argument("--motifs", required=True, help="MEME motif database")
    parser.add_argument("--out-dir", required=True, help="Output directory")
    parser.add_argument("--flank", type=int, default=10, help="Sequence flank in bp")
    parser.add_argument(
        "--p-threshold", type=float, default=1e-5, help="FIMO p-value threshold"
    )
    parser.add_argument(
        "--ambiguity-fold",
        type=float,
        default=10.0,
        help="Retain TFs with p <= best p times this fold",
    )
    parser.add_argument("--jobs", type=int, default=4, help="Parallel FIMO jobs")
    parser.add_argument("--fimo", default="fimo", help="FIMO executable")
    parser.add_argument(
        "--limit",
        type=int,
        help="Analyze only the first N footprints (intended for validation)",
    )
    return parser.parse_args()


def load_footprints(path, cell, limit=None):
    footprints = pd.read_csv(path, sep="\t")
    if limit is not None:
        footprints = footprints.head(limit)
    required = {"Chrom", "Start", "End"}
    missing = required - set(footprints.columns)
    if missing:
        raise ValueError(f"Missing footprint columns: {sorted(missing)}")
    footprints = footprints.copy()
    footprints["Start"] = pd.to_numeric(footprints["Start"], errors="raise").astype(int)
    footprints["End"] = pd.to_numeric(footprints["End"], errors="raise").astype(int)
    footprints.insert(
        0,
        "footprint_id",
        [f"{cell}_fp_{index:07d}" for index in range(1, len(footprints) + 1)],
    )
    return footprints


def write_fasta_chunks(footprints, reference, flank, work_dir, jobs):
    fasta = pyfaidx.Fasta(reference, as_raw=True, sequence_always_upper=True)
    handles = []
    paths = []
    for index in range(jobs):
        path = work_dir / f"footprints_{index:02d}.fa"
        paths.append(path)
        handles.append(path.open("w", encoding="utf-8"))

    metadata = []
    try:
        for row_index, row in enumerate(footprints.itertuples(index=False)):
            chrom = row.Chrom
            chrom_length = len(fasta[chrom])
            padded_start = max(0, row.Start - flank)
            padded_end = min(chrom_length, row.End + flank)
            sequence = str(fasta[chrom][padded_start:padded_end])
            handles[row_index % jobs].write(f">{row.footprint_id}\n{sequence}\n")
            metadata.append(
                {
                    "footprint_id": row.footprint_id,
                    "padded_start": padded_start,
                    "padded_end": padded_end,
                }
            )
    finally:
        for handle in handles:
            handle.close()
        fasta.close()
    return paths, pd.DataFrame(metadata)


def run_fimo(fimo, motifs, fasta_path, output_path, threshold):
    command = [
        fimo,
        "--verbosity",
        "1",
        "--text",
        "--no-qvalue",
        "--thresh",
        str(threshold),
        "--max-stored-scores",
        "2000000",
        motifs,
        str(fasta_path),
    ]
    with output_path.open("w", encoding="utf-8") as handle:
        subprocess.run(command, check=True, stdout=handle)
    return output_path


def read_fimo_hits(paths, metadata, footprints):
    chunks = []
    footprint_coords = footprints[
        ["footprint_id", "Chrom", "Start", "End"]
    ]
    context = metadata.merge(footprint_coords, on="footprint_id", how="left")
    for path in paths:
        if path.stat().st_size == 0:
            continue
        hits = pd.read_csv(path, sep="\t", comment="#", low_memory=False)
        if hits.empty:
            continue
        hits = hits.rename(
            columns={
                "sequence_name": "footprint_id",
                "p-value": "motif_p_value",
                "motif_alt_id": "motif_TF",
            }
        )
        hits = hits.merge(context, on="footprint_id", how="left", validate="many_to_one")
        hits["motif_genomic_start"] = hits["padded_start"] + hits["start"] - 1
        hits["motif_genomic_end"] = hits["padded_start"] + hits["stop"]
        hits["motif_center"] = (
            hits["motif_genomic_start"] + hits["motif_genomic_end"]
        ) / 2.0
        hits = hits[
            (hits["motif_center"] >= hits["Start"])
            & (hits["motif_center"] < hits["End"])
        ].copy()
        hits["motif_TF"] = hits["motif_TF"].replace("", np.nan).fillna(
            hits["motif_id"]
        )
        chunks.append(hits)
    if not chunks:
        return pd.DataFrame()
    hits = pd.concat(chunks, ignore_index=True)
    return hits.sort_values(
        ["footprint_id", "motif_p_value", "score", "motif_id"],
        ascending=[True, True, False, True],
    ).reset_index(drop=True)


def ordered_unique(values):
    return ";".join(dict.fromkeys(str(value) for value in values))


def build_assignments(footprints, hits, ambiguity_fold):
    output = footprints.copy()
    if hits.empty:
        empty_columns = [
            "primary_TF",
            "primary_motif_id",
            "primary_motif_p_value",
            "primary_motif_score",
            "primary_motif_strand",
            "motif_genomic_start",
            "motif_genomic_end",
            "primary_matched_sequence",
            "candidate_TFs",
            "candidate_motif_ids",
        ]
        for column in empty_columns:
            output[column] = np.nan
        output["n_candidate_TFs"] = 0
        output["n_centered_motif_hits"] = 0
        output["motif_assignment_status"] = "no_significant_motif"
        return output

    primary_columns = [
        "footprint_id",
        "motif_TF",
        "motif_id",
        "motif_p_value",
        "score",
        "strand",
        "motif_genomic_start",
        "motif_genomic_end",
        "matched_sequence",
    ]
    primary = hits.drop_duplicates("footprint_id", keep="first")[primary_columns]
    primary = primary.rename(
        columns={
            "motif_TF": "primary_TF",
            "motif_id": "primary_motif_id",
            "motif_p_value": "primary_motif_p_value",
            "score": "primary_motif_score",
            "strand": "primary_motif_strand",
            "matched_sequence": "primary_matched_sequence",
        }
    )

    best_p = primary[["footprint_id", "primary_motif_p_value"]]
    candidates = hits.merge(best_p, on="footprint_id", how="left")
    candidates = candidates[
        candidates["motif_p_value"]
        <= candidates["primary_motif_p_value"] * ambiguity_fold
    ]
    candidate_summary = candidates.groupby("footprint_id", sort=False).agg(
        candidate_TFs=("motif_TF", ordered_unique),
        candidate_motif_ids=("motif_id", ordered_unique),
        n_candidate_TFs=("motif_TF", "nunique"),
    ).reset_index()
    hit_counts = hits.groupby("footprint_id").size().rename("n_centered_motif_hits")

    output = output.merge(primary, on="footprint_id", how="left")
    output = output.merge(candidate_summary, on="footprint_id", how="left")
    output = output.merge(hit_counts, on="footprint_id", how="left")
    output["n_centered_motif_hits"] = output["n_centered_motif_hits"].fillna(0).astype(int)
    output["n_candidate_TFs"] = output["n_candidate_TFs"].fillna(0).astype(int)
    output["motif_assignment_status"] = np.select(
        [
            output["n_centered_motif_hits"].eq(0),
            output["n_candidate_TFs"].eq(1),
        ],
        ["no_significant_motif", "unique_best_TF"],
        default="ambiguous_TF_family",
    )
    return output


def write_outputs(out_dir, cell, assignments, hits, args):
    stem = f"{cell}.new_FOODIE_footprint_TF_motif_assignments"
    assignment_path = out_dir / f"{stem}.tsv.gz"
    assignments.to_csv(assignment_path, sep="\t", index=False, compression="gzip")

    hit_path = out_dir / f"{cell}.new_FOODIE_centered_motif_hits.tsv.gz"
    if hits.empty:
        with gzip.open(hit_path, "wt", encoding="utf-8") as handle:
            handle.write("")
    else:
        hit_columns = [
            "footprint_id",
            "Chrom",
            "Start",
            "End",
            "motif_id",
            "motif_TF",
            "motif_p_value",
            "score",
            "strand",
            "motif_genomic_start",
            "motif_genomic_end",
            "matched_sequence",
        ]
        hits[hit_columns].to_csv(
            hit_path, sep="\t", index=False, compression="gzip"
        )

    counts = assignments["motif_assignment_status"].value_counts().to_dict()
    summary = {
        "cell": cell,
        "footprints": int(len(assignments)),
        "assigned_primary_TF": int(assignments["primary_TF"].notna().sum()),
        "assignment_rate": float(assignments["primary_TF"].notna().mean()),
        "unique_best_TF": int(counts.get("unique_best_TF", 0)),
        "ambiguous_TF_family": int(counts.get("ambiguous_TF_family", 0)),
        "no_significant_motif": int(counts.get("no_significant_motif", 0)),
        "centered_motif_hits": int(len(hits)),
        "flank_bp": args.flank,
        "fimo_p_threshold": args.p_threshold,
        "ambiguity_fold": args.ambiguity_fold,
        "motif_database": str(args.motifs),
        "coordinate_convention": "BED 0-based, half-open",
    }
    (out_dir / f"{cell}.new_FOODIE_footprint_TF_motif_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return summary


def main():
    args = parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    footprints = load_footprints(args.footprints, args.cell, args.limit)

    with tempfile.TemporaryDirectory(dir=out_dir, prefix=f"{args.cell}_fimo_") as temp:
        work_dir = Path(temp)
        fasta_paths, metadata = write_fasta_chunks(
            footprints, args.reference, args.flank, work_dir, args.jobs
        )
        fimo_paths = [work_dir / f"fimo_{index:02d}.tsv" for index in range(args.jobs)]
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as executor:
            futures = [
                executor.submit(
                    run_fimo,
                    args.fimo,
                    args.motifs,
                    fasta_path,
                    output_path,
                    args.p_threshold,
                )
                for fasta_path, output_path in zip(fasta_paths, fimo_paths)
            ]
            for future in concurrent.futures.as_completed(futures):
                future.result()
        hits = read_fimo_hits(fimo_paths, metadata, footprints)

    assignments = build_assignments(footprints, hits, args.ambiguity_fold)
    summary = write_outputs(out_dir, args.cell, assignments, hits, args)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
