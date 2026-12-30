#!/usr/bin/env python3
"""Prepare matched hg38 loci for SuSiE-RSS and FINEMAP.

The retained variants must be observed in the GWAS, represented in the GCTB
13M universe, and present in the UKB 25K EUR PLINK panel. Effect estimates are
oriented to PLINK allele 1 so a single signed LD matrix can be shared by both
fine-mapping methods.
"""

import argparse
import csv
import gzip
import math
from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, TextIO, Tuple


REQUIRED_COLUMNS = {
    "ID",
    "CHROM",
    "GENPOS",
    "ALLELE0",
    "ALLELE1",
    "A1FREQ",
    "INFO",
    "N",
    "BETA",
    "SE",
    "LOG10P",
    "p_regenie",
}


@dataclass(frozen=True)
class Candidate:
    variant_id: str
    chrom: int
    position: int
    log10p: float
    p_value: float


@dataclass
class Locus:
    trait: str
    chrom: int
    start: int
    end: int
    lead: Candidate
    locus_id: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trait", required=True)
    parser.add_argument("--sumstats", required=True, type=Path)
    parser.add_argument(
        "--candidate-file",
        type=Path,
        help="Optional prefiltered significant-variant table from the shell wrapper",
    )
    parser.add_argument("--snp-info", required=True, type=Path)
    parser.add_argument(
        "--ld-prefix-pattern",
        required=True,
        help="PLINK prefix containing a literal {chrom} placeholder",
    )
    parser.add_argument("--output-root", required=True, type=Path)
    parser.add_argument("--window-bp", type=int, default=1_500_000)
    parser.add_argument("--p-threshold", type=float, default=5e-8)
    parser.add_argument("--min-info", type=float, default=0.9)
    parser.add_argument("--min-maf", type=float, default=0.01)
    parser.add_argument(
        "--max-loci",
        type=int,
        default=0,
        help="Limit loci for a pilot; zero keeps all loci",
    )
    return parser.parse_args()


def open_text(path: Path) -> TextIO:
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open()


def numeric(value: str) -> Optional[float]:
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def parse_chrom(value: str) -> Optional[int]:
    value = value.removeprefix("chr")
    try:
        chrom = int(value)
    except ValueError:
        return None
    return chrom if 1 <= chrom <= 22 else None


def row_passes_qc(
    row: Dict[str, str], min_info: float, min_maf: float
) -> Optional[Tuple[int, int, float, float, float, float]]:
    chrom = parse_chrom(row["CHROM"])
    position = numeric(row["GENPOS"])
    info = numeric(row["INFO"])
    frequency = numeric(row["A1FREQ"])
    sample_size = numeric(row["N"])
    standard_error = numeric(row["SE"])
    if None in (chrom, position, info, frequency, sample_size, standard_error):
        return None
    position_int = int(position)
    if chrom == 6 and 25_000_000 <= position_int <= 34_000_000:
        return None
    if info < min_info or not min_maf <= frequency <= 1 - min_maf:
        return None
    if sample_size <= 0 or standard_error <= 0:
        return None
    return chrom, position_int, frequency, sample_size, standard_error, info


def p_and_log10p(row: Dict[str, str]) -> Tuple[Optional[float], Optional[float]]:
    p_value = numeric(row["p_regenie"])
    log10p = numeric(row["LOG10P"])
    if log10p is None and p_value is not None and p_value > 0:
        log10p = -math.log10(p_value)
    if p_value is None or p_value <= 0:
        p_value = 10 ** (-min(log10p, 300)) if log10p is not None else None
    return p_value, log10p


def read_candidates(args: argparse.Namespace, qc: Counter) -> List[Candidate]:
    candidates: List[Candidate] = []
    threshold_log10p = -math.log10(args.p_threshold)
    if args.candidate_file is not None:
        with args.candidate_file.open() as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            required = {"ID", "CHROM", "GENPOS", "LOG10P", "p_regenie"}
            missing = required.difference(reader.fieldnames or [])
            if missing:
                raise SystemExit(f"Missing candidate columns: {sorted(missing)}")
            for row in reader:
                chrom = parse_chrom(row["CHROM"])
                position = numeric(row["GENPOS"])
                p_value, log10p = p_and_log10p(row)
                if chrom is None or position is None or log10p is None:
                    continue
                if log10p >= threshold_log10p:
                    candidates.append(
                        Candidate(
                            row["ID"], chrom, int(position), log10p, p_value or 1e-300
                        )
                    )
        qc["used_fast_candidate_prefilter"] = 1
        qc["genome_wide_significant_variants"] = len(candidates)
        return candidates
    with open_text(args.sumstats) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = REQUIRED_COLUMNS.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"Missing summary-statistic columns: {sorted(missing)}")
        for row in reader:
            qc["source_rows"] += 1
            parsed = row_passes_qc(row, args.min_info, args.min_maf)
            if parsed is None:
                qc["failed_source_qc"] += 1
                continue
            chrom, position, _, _, _, _ = parsed
            p_value, log10p = p_and_log10p(row)
            if log10p is None or log10p < threshold_log10p:
                continue
            candidates.append(
                Candidate(row["ID"], chrom, position, log10p, p_value or 1e-300)
            )
    qc["genome_wide_significant_variants"] = len(candidates)
    return candidates


def select_nonoverlapping_loci(
    trait: str, candidates: Iterable[Candidate], window_bp: int, max_loci: int
) -> List[Locus]:
    independent_leads: List[Candidate] = []
    lead_windows: Dict[int, List[Tuple[int, int]]] = defaultdict(list)
    ranked = sorted(candidates, key=lambda item: (-item.log10p, item.chrom, item.position))
    for candidate in ranked:
        start = max(1, candidate.position - window_bp)
        end = candidate.position + window_bp
        if any(old_start <= candidate.position <= old_end for old_start, old_end in lead_windows[candidate.chrom]):
            continue
        independent_leads.append(candidate)
        lead_windows[candidate.chrom].append((start, end))

    # Merge overlapping 3-Mb lead windows up to 6 Mb. If a chain would exceed
    # 6 Mb, split at the midpoint between adjacent independent leads so no
    # significant signal falls outside the prepared loci.
    groups = []
    for chrom in sorted({lead.chrom for lead in independent_leads}):
        chrom_leads = sorted(
            (lead for lead in independent_leads if lead.chrom == chrom),
            key=lambda item: item.position,
        )
        current = None
        for lead in chrom_leads:
            nominal_start = max(1, lead.position - window_bp)
            nominal_end = lead.position + window_bp
            if current is None:
                current = {
                    "chrom": chrom,
                    "start": nominal_start,
                    "end": nominal_end,
                    "leads": [lead],
                }
                continue
            merged_end = max(current["end"], nominal_end)
            if nominal_start <= current["end"] and merged_end - current["start"] <= 4 * window_bp:
                current["end"] = merged_end
                current["leads"].append(lead)
                continue
            if nominal_start <= current["end"]:
                boundary = (current["leads"][-1].position + lead.position) // 2
                current["end"] = boundary
                nominal_start = boundary + 1
            groups.append(current)
            current = {
                "chrom": chrom,
                "start": nominal_start,
                "end": nominal_end,
                "leads": [lead],
            }
        if current is not None:
            groups.append(current)

    loci = []
    for group in groups:
        lead = max(group["leads"], key=lambda item: item.log10p)
        locus_id = f"{trait}_chr{group['chrom']}_{group['start']}_{group['end']}"
        loci.append(
            Locus(
                trait,
                group["chrom"],
                group["start"],
                group["end"],
                lead,
                locus_id,
            )
        )
    if max_loci:
        loci = sorted(loci, key=lambda item: item.lead.log10p, reverse=True)[:max_loci]
    return sorted(loci, key=lambda item: (item.chrom, item.start))


class LocusIndex:
    def __init__(self, loci: List[Locus]):
        self.loci_by_chrom: Dict[int, List[Locus]] = defaultdict(list)
        self.starts_by_chrom: Dict[int, List[int]] = {}
        for locus in loci:
            self.loci_by_chrom[locus.chrom].append(locus)
        for chrom, chrom_loci in self.loci_by_chrom.items():
            chrom_loci.sort(key=lambda item: item.start)
            self.starts_by_chrom[chrom] = [item.start for item in chrom_loci]

    def find(self, chrom: int, position: int) -> Optional[Locus]:
        starts = self.starts_by_chrom.get(chrom)
        if not starts:
            return None
        index = bisect_right(starts, position) - 1
        if index < 0:
            return None
        locus = self.loci_by_chrom[chrom][index]
        return locus if position <= locus.end else None


def load_gctb_universe(
    snp_info: Path, index: LocusIndex, qc: Counter
) -> Dict[str, Locus]:
    allowed: Dict[str, Locus] = {}
    with snp_info.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"Chrom", "ID", "PhysPos"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"Missing snp.info columns: {sorted(missing)}")
        for row in reader:
            chrom = parse_chrom(row["Chrom"])
            position = numeric(row["PhysPos"])
            if chrom is None or position is None or position <= 0:
                continue
            locus = index.find(chrom, int(position))
            if locus is not None:
                allowed[row["ID"]] = locus
    qc["gctb_variants_in_loci"] = len(allowed)
    return allowed


def load_ld_variants(
    args: argparse.Namespace,
    index: LocusIndex,
    allowed: Dict[str, Locus],
    qc: Counter,
) -> Dict[str, Dict[Tuple[int, int, Tuple[str, str]], Tuple[str, int, int, str, str, int]]]:
    records: Dict[
        str,
        Dict[Tuple[int, int, Tuple[str, str]], Tuple[str, int, int, str, str, int]],
    ] = defaultdict(dict)
    ambiguous_keys = defaultdict(set)
    for chrom in sorted(index.loci_by_chrom):
        bim_path = Path(args.ld_prefix_pattern.format(chrom=chrom) + ".bim")
        if not bim_path.is_file():
            raise SystemExit(f"Missing LD BIM: {bim_path}")
        with bim_path.open() as handle:
            for order, line in enumerate(handle):
                fields = line.split()
                if len(fields) < 6:
                    raise SystemExit(f"Malformed BIM row in {bim_path}: {line.rstrip()}")
                position = int(fields[3])
                locus = index.find(chrom, position)
                if locus is None or allowed.get(fields[1]) != locus:
                    continue
                allele1, allele2 = fields[4].upper(), fields[5].upper()
                if len(allele1) != 1 or len(allele2) != 1:
                    qc["non_snv"] += 1
                    continue
                coordinate_key = (chrom, position, tuple(sorted((allele1, allele2))))
                if coordinate_key in ambiguous_keys[locus.locus_id]:
                    continue
                if coordinate_key in records[locus.locus_id]:
                    qc["duplicate_ld_coordinate_alleles"] += 1
                    records[locus.locus_id].pop(coordinate_key)
                    ambiguous_keys[locus.locus_id].add(coordinate_key)
                    continue
                records[locus.locus_id][coordinate_key] = (
                    fields[1],
                    chrom,
                    position,
                    allele1,
                    allele2,
                    order,
                )
    qc["gctb_and_ld_variants_in_loci"] = sum(map(len, records.values()))
    return records


def collect_observed_variants(
    args: argparse.Namespace,
    index: LocusIndex,
    ld_records: Dict[
        str,
        Dict[Tuple[int, int, Tuple[str, str]], Tuple[str, int, int, str, str, int]],
    ],
    qc: Counter,
) -> Dict[str, List[Dict[str, object]]]:
    retained: Dict[str, Dict[str, Dict[str, object]]] = defaultdict(dict)
    with open_text(args.sumstats) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            parsed = row_passes_qc(row, args.min_info, args.min_maf)
            if parsed is None:
                continue
            chrom, position, source_frequency, sample_size, standard_error, info = parsed
            locus = index.find(chrom, position)
            if locus is None:
                continue
            source_a0 = row["ALLELE0"].upper()
            source_a1 = row["ALLELE1"].upper()
            coordinate_key = (
                chrom,
                position,
                tuple(sorted((source_a0, source_a1))),
            )
            ld_variant = ld_records.get(locus.locus_id, {}).get(coordinate_key)
            if ld_variant is None:
                qc["not_in_matched_reference"] += 1
                continue
            canonical_id, ld_chrom, ld_position, ld_a1, ld_a2, order = ld_variant
            if ld_chrom != chrom or ld_position != position:
                qc["coordinate_mismatch"] += 1
                continue
            beta = numeric(row["BETA"])
            if beta is None:
                qc["bad_beta"] += 1
                continue
            if source_a1 == ld_a1 and source_a0 == ld_a2:
                oriented_beta = beta
                oriented_frequency = source_frequency
                flipped = 0
            elif source_a1 == ld_a2 and source_a0 == ld_a1:
                oriented_beta = -beta
                oriented_frequency = 1 - source_frequency
                flipped = 1
            else:
                qc["allele_mismatch"] += 1
                continue
            p_value, log10p = p_and_log10p(row)
            if p_value is None or log10p is None:
                qc["bad_p"] += 1
                continue
            if canonical_id in retained[locus.locus_id]:
                qc["duplicate_summary_id"] += 1
                continue
            retained[locus.locus_id][canonical_id] = {
                "rsid": canonical_id,
                "chromosome": ld_chrom,
                "position": ld_position,
                "allele1": ld_a1,
                "allele2": ld_a2,
                "maf": min(oriented_frequency, 1 - oriented_frequency),
                "beta": oriented_beta,
                "se": standard_error,
                "p": max(p_value, 1e-300),
                "n": sample_size,
                "z": oriented_beta / standard_error,
                "info": info,
                "effect_allele_frequency": oriented_frequency,
                "source_allele1": source_a1,
                "source_allele0": source_a0,
                "source_id": row["ID"],
                "beta_flipped": flipped,
                "source_log10p": log10p,
                "_order": order,
            }
    ordered: Dict[str, List[Dict[str, object]]] = {}
    for locus_id, variants in retained.items():
        ordered[locus_id] = sorted(variants.values(), key=lambda row: row["_order"])
    qc["retained_observed_variants"] = sum(map(len, ordered.values()))
    return ordered


def write_outputs(
    args: argparse.Namespace,
    loci: List[Locus],
    variants: Dict[str, List[Dict[str, object]]],
    qc: Counter,
) -> None:
    loci_root = args.output_root / "loci"
    manifest_root = args.output_root / "trait_manifests"
    qc_root = args.output_root / "qc"
    for path in (loci_root, manifest_root, qc_root):
        path.mkdir(parents=True, exist_ok=True)

    fieldnames = [
        "rsid",
        "chromosome",
        "position",
        "allele1",
        "allele2",
        "maf",
        "beta",
        "se",
        "p",
        "n",
        "z",
        "info",
        "effect_allele_frequency",
        "source_allele1",
        "source_allele0",
        "source_id",
        "beta_flipped",
        "source_log10p",
    ]
    manifest_path = manifest_root / f"{args.trait}.tsv"
    with manifest_path.open("w", newline="") as manifest_handle:
        manifest_fields = [
            "trait",
            "locus_id",
            "chrom",
            "start",
            "end",
            "lead_variant",
            "lead_position",
            "lead_p",
            "lead_log10p",
            "n_variants_raw",
        ]
        manifest = csv.DictWriter(
            manifest_handle,
            fieldnames=manifest_fields,
            delimiter="\t",
            lineterminator="\n",
        )
        manifest.writeheader()
        for locus in loci:
            locus_variants = variants.get(locus.locus_id, [])
            locus_dir = loci_root / locus.locus_id
            locus_dir.mkdir(parents=True, exist_ok=True)
            summary_path = locus_dir / "summary.raw.tsv"
            with summary_path.open("w", newline="") as summary_handle:
                writer = csv.DictWriter(
                    summary_handle,
                    fieldnames=fieldnames,
                    delimiter="\t",
                    lineterminator="\n",
                )
                writer.writeheader()
                for row in locus_variants:
                    writer.writerow({field: row[field] for field in fieldnames})
            with (locus_dir / "variants.extract").open("w") as extract_handle:
                for row in locus_variants:
                    extract_handle.write(f"{row['rsid']}\n")
            manifest.writerow(
                {
                    "trait": args.trait,
                    "locus_id": locus.locus_id,
                    "chrom": locus.chrom,
                    "start": locus.start,
                    "end": locus.end,
                    "lead_variant": locus.lead.variant_id,
                    "lead_position": locus.lead.position,
                    "lead_p": locus.lead.p_value,
                    "lead_log10p": locus.lead.log10p,
                    "n_variants_raw": len(locus_variants),
                }
            )
    qc["selected_loci"] = len(loci)
    with (qc_root / f"{args.trait}.prepare.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "count"])
        for metric in sorted(qc):
            writer.writerow([metric, qc[metric]])


def main() -> None:
    args = parse_args()
    if "{chrom}" not in args.ld_prefix_pattern:
        raise SystemExit("--ld-prefix-pattern must contain {chrom}")
    qc: Counter = Counter()
    candidates = read_candidates(args, qc)
    print(f"{args.trait}: found {len(candidates)} significant variants", flush=True)
    if not candidates:
        write_outputs(args, [], {}, qc)
        print(f"Prepared {args.trait}: no genome-wide significant loci")
        return
    loci = select_nonoverlapping_loci(
        args.trait, candidates, args.window_bp, args.max_loci
    )
    print(f"{args.trait}: selected {len(loci)} loci", flush=True)
    index = LocusIndex(loci)
    allowed = load_gctb_universe(args.snp_info, index, qc)
    print(f"{args.trait}: {len(allowed)} GCTB-universe variants in loci", flush=True)
    ld_records = load_ld_variants(args, index, allowed, qc)
    print(
        f"{args.trait}: {sum(map(len, ld_records.values()))} variants also in LD panel",
        flush=True,
    )
    variants = collect_observed_variants(args, index, ld_records, qc)
    write_outputs(args, loci, variants, qc)
    print(
        f"Prepared {args.trait}: {len(loci)} loci, "
        f"{qc['retained_observed_variants']} matched observed variants"
    )


if __name__ == "__main__":
    main()
