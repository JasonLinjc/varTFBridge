#!/usr/bin/env python3
"""Score K562 fine-mapped variants with ChromBPNet or Cherimoya.

The two oracles use the same 2,114-bp input and a 501-bp central scoring
window.  Raw effects are log2 fold changes of the predicted accessibility
sum, while effect percentiles are evaluated against each oracle/track's own
background distribution.  Raw magnitudes must not be compared across the
two model families.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import logging
from pathlib import Path
from typing import Iterable

import pysam


LOGGER = logging.getLogger("k562_accessibility_oracle")

CHROMBPNET_TRACKS = {
    "DNASE": {
        "track_id": "DNASE:K562",
        "encode_file": "ENCFF574YLK",
        "encode_experiment": "ENCSR000EOT",
        "annotation_accession": "ENCSR296UHQ",
    },
    "ATAC": {
        "track_id": "ATAC:K562",
        "encode_file": "ENCFF984RAF",
        "encode_experiment": "ENCSR868FGK",
        "annotation_accession": "ENCSR467RSV",
    },
}

CHERIMOYA_TRACKS = {
    "DNASE": {
        "track_id": "DNASE:ENCSR000EOT",
        "encode_experiment": "ENCSR000EOT",
        "annotation_accession": "ENCSR296UHQ",
    },
    "ATAC": {
        "track_id": "ATAC:ENCSR868FGK",
        "encode_experiment": "ENCSR868FGK",
        "annotation_accession": "ENCSR467RSV",
    },
}

OUTPUT_FIELDS = [
    "variant_id",
    "chromosome",
    "start_0based",
    "position_1based",
    "reference_allele",
    "alternate_allele",
    "max_PIP",
    "top_trait",
    "footprint_region",
    "oracle",
    "assay",
    "track_id",
    "encode_file",
    "encode_experiment",
    "annotation_accession",
    "fold",
    "model_type",
    "model_path",
    "model_sha256",
    "reference_sequence_check",
    "ref_accessibility_sum_501bp",
    "alt_accessibility_sum_501bp",
    "alt_vs_ref_log2fc",
    "direction",
    "effect_percentile",
    "effect_exceedance",
    "reference_activity_percentile",
    "status",
    "error",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--oracle", choices=("chrombpnet", "cherimoya"), required=True)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--background-dir", type=Path, required=True)
    parser.add_argument("--assays", default="DNASE,ATAC")
    parser.add_argument(
        "--variant-ids",
        default="",
        help="Optional comma-separated variant IDs; otherwise score every input row.",
    )
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Retain completed oracle/assay/variant rows and score only missing rows.",
    )
    return parser.parse_args()


def sha256sum(path: str | Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_variants(path: Path, variant_ids: set[str], limit: int | None) -> list[dict]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if variant_ids:
        rows = [row for row in rows if row["SNP"] in variant_ids]
        missing = variant_ids.difference(row["SNP"] for row in rows)
        if missing:
            raise ValueError(f"Variant IDs absent from input: {sorted(missing)}")
    if limit is not None:
        rows = rows[:limit]
    return rows


def validate_reference(rows: Iterable[dict], fasta_path: Path) -> None:
    fasta = pysam.FastaFile(str(fasta_path))
    errors = []
    try:
        for row in rows:
            chrom = row["harmonized_chromosome"]
            start = int(row["harmonized_position"])
            ref = row["reference_allele"].upper()
            observed = fasta.fetch(chrom, start, start + len(ref)).upper()
            if observed != ref:
                errors.append(f"{row['SNP']} {chrom}:{start} expected {ref}, FASTA {observed}")
    finally:
        fasta.close()
    if errors:
        preview = "\n".join(errors[:20])
        raise ValueError(f"Reference validation failed for {len(errors)} rows:\n{preview}")


def read_completed(path: Path) -> tuple[list[dict], set[tuple[str, str, str]]]:
    if not path.exists():
        return [], set()
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    rows = [row for row in rows if row.get("status") == "ok"]
    completed = {
        (row["oracle"], row["assay"], row["variant_id"])
        for row in rows
    }
    return rows, completed


def write_rows(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def create_oracle(name: str, assay: str, reference: Path):
    if name == "chrombpnet":
        from chorus.oracles.chrombpnet import ChromBPNetOracle

        oracle = ChromBPNetOracle(
            use_environment=False,
            reference_fasta=str(reference),
            device="cpu",
        )
        oracle.load_pretrained_model(
            assay=assay,
            cell_type="K562",
            fold=0,
            model_type="chrombpnet_nobias",
        )
        return oracle, CHROMBPNET_TRACKS[assay]

    from chorus.oracles.cherimoya import CherimoyaOracle

    metadata = CHERIMOYA_TRACKS[assay]
    oracle = CherimoyaOracle(
        use_environment=False,
        reference_fasta=str(reference),
        device="cpu",
    )
    oracle.load_pretrained_model(
        assay=assay,
        encode_id=metadata["encode_experiment"],
        fold=0,
    )
    return oracle, metadata


def predict_variant(oracle, chrom: str, start: int, ref: str, alt: str, track_id: str):
    """Predict one variant while retaining valid indel allele profiles.

    Chorus computes a convenience ``alt - ref`` array after prediction.  For
    indels the two arrays legitimately have different lengths, and that
    convenience subtraction raises even though both allele predictions are
    valid.  Build the same variant-centred intervals and call the allele
    prediction primitive directly for indels; downstream scoring uses each
    allele's 501-bp centred sum and does not require elementwise subtraction.
    """
    position = start + 1
    if len(ref) == len(alt):
        return oracle.predict_variant_effect(
            genomic_region=f"{chrom}:{position}-{position}",
            variant_position=f"{chrom}:{position}",
            alleles=[ref, alt],
            assay_ids=[track_id],
        )

    from chorus.core.interval import GenomeRef, Interval

    sequence_length = int(oracle.sequence_length)
    window_start = max(0, start - sequence_length // 2)
    window_end = window_start + sequence_length
    reference_interval = Interval.make(
        GenomeRef(
            chrom=chrom,
            start=window_start,
            end=window_end,
            fasta=oracle.reference_fasta,
        )
    )
    query_position = reference_interval.ref2query(start, ref_global=True)
    intervals = {
        "reference": reference_interval,
        "alt_1": reference_interval.replace(
            seq=alt,
            start=query_position,
            end=query_position + len(ref),
        ),
    }
    return {
        "predictions": oracle._predict_alleles(intervals, [track_id]),
        "variant_info": {
            "position": f"{chrom}:{position}",
            "ref": ref,
            "alts": [alt],
        },
    }


def score_one(oracle, normalizer, oracle_name: str, assay: str, metadata: dict, row: dict) -> dict:
    chrom = row["harmonized_chromosome"]
    start = int(row["harmonized_position"])
    position = start + 1
    ref = row["reference_allele"].upper()
    alt = row["alternate_allele"].upper()
    track_id = metadata["track_id"]

    common = {
        "variant_id": row["SNP"],
        "chromosome": chrom,
        "start_0based": start,
        "position_1based": position,
        "reference_allele": ref,
        "alternate_allele": alt,
        "max_PIP": row.get("max_PIP", ""),
        "top_trait": row.get("top_trait", ""),
        "footprint_region": row.get("footprint_region", ""),
        "oracle": oracle_name,
        "assay": assay,
        "track_id": track_id,
        "encode_file": metadata.get("encode_file", ""),
        "encode_experiment": metadata["encode_experiment"],
        "annotation_accession": metadata["annotation_accession"],
        "fold": 0,
        "model_type": "chrombpnet_nobias" if oracle_name == "chrombpnet" else "CATv1",
        "model_path": str(oracle.model_path),
        "model_sha256": "",
        "reference_sequence_check": "pass",
        "status": "error",
        "error": "",
    }

    try:
        result = predict_variant(oracle, chrom, start, ref, alt, track_id)
        predictions = result["predictions"]
        ref_prediction = predictions["reference"]
        alt_key = "alt_1"
        alt_prediction = predictions[alt_key]
        prediction_key = track_id if track_id in ref_prediction else next(iter(ref_prediction))

        from chorus.analysis.scorers import score_track_effect

        effect = score_track_effect(
            ref_prediction[prediction_key],
            alt_prediction[prediction_key],
            chrom,
            position,
        )
        if effect is None:
            raise RuntimeError("The oracle returned predictions but the 501-bp scorer failed")

        raw = float(effect["raw_score"])
        q = normalizer.effect_percentile(
            oracle_name,
            track_id,
            abs(raw),
            signed=False,
        )
        exceedance = normalizer.effect_exceedance(
            oracle_name,
            track_id,
            abs(raw),
            signed=False,
        )
        activity = normalizer.activity_percentile(
            oracle_name,
            track_id,
            float(effect["ref_value"]),
        )

        common.update(
            {
                "ref_accessibility_sum_501bp": effect["ref_value"],
                "alt_accessibility_sum_501bp": effect["alt_value"],
                "alt_vs_ref_log2fc": raw,
                "direction": "gain" if raw > 0 else "loss" if raw < 0 else "neutral",
                "effect_percentile": "" if q is None else q,
                "effect_exceedance": "" if exceedance is None else exceedance,
                "reference_activity_percentile": "" if activity is None else activity,
                "status": "ok",
            }
        )
    except Exception as exc:  # continue the batch and make failures explicit
        common["error"] = f"{type(exc).__name__}: {exc}"
        LOGGER.exception("Failed %s %s %s", oracle_name, assay, row["SNP"])
    return common


def main() -> None:
    args = parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    assays = [assay.strip().upper() for assay in args.assays.split(",") if assay.strip()]
    if not assays or any(assay not in {"DNASE", "ATAC"} for assay in assays):
        raise ValueError("--assays must contain DNASE and/or ATAC")

    requested_ids = {value for value in args.variant_ids.split(",") if value}
    variants = load_variants(args.input, requested_ids, args.limit)
    validate_reference(variants, args.reference)

    from chorus.analysis.normalization import get_normalizer

    normalizer = get_normalizer(args.oracle, cache_dir=str(args.background_dir))
    if normalizer is None:
        raise RuntimeError(f"No per-track background is available for {args.oracle}")

    output_rows, completed = read_completed(args.output) if args.resume else ([], set())
    for assay in assays:
        oracle, metadata = create_oracle(args.oracle, assay, args.reference)
        model_hash = sha256sum(oracle.model_path)
        for index, variant in enumerate(variants, start=1):
            key = (args.oracle, assay, variant["SNP"])
            if key in completed:
                continue
            scored = score_one(oracle, normalizer, args.oracle, assay, metadata, variant)
            scored["model_sha256"] = model_hash
            output_rows.append(scored)
            write_rows(args.output, output_rows)
            if index % 25 == 0 or index == len(variants):
                LOGGER.info("%s %s: %d/%d", args.oracle, assay, index, len(variants))


if __name__ == "__main__":
    main()
