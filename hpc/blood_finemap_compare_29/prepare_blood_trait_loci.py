#!/usr/bin/env python3
"""Prepare allele-matched hg38 blood-trait loci for SuSiE-RSS and FINEMAP.

The EUR_CELL_2020 inputs contain SNP, A1, A2, Z and N but no coordinates or
allele frequencies. Coordinates and MAF are recovered by rsID from the hg38
13M reference, and every retained SNP must also occur in the hg38 UKB 25K EUR
PLINK panel. Z scores are oriented to PLINK allele 1. For programs requiring
beta and SE, beta=Z/sqrt(N) and SE=1/sqrt(N); these are standardized working
values, not effects in the original phenotype units.
"""

import argparse
import csv
import gzip
import math
from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


BASES = {"A", "C", "G", "T"}
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


@dataclass(frozen=True)
class Candidate:
    variant_id: str
    a1: str
    a2: str
    z: float
    n: float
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


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trait", required=True)
    parser.add_argument("--sumstats", required=True, type=Path)
    parser.add_argument("--candidate-file", required=True, type=Path)
    parser.add_argument("--snp-info", required=True, type=Path)
    parser.add_argument("--ld-prefix-pattern", required=True)
    parser.add_argument("--output-root", required=True, type=Path)
    parser.add_argument("--expected-n", type=float, default=408112)
    parser.add_argument("--window-bp", type=int, default=1_500_000)
    parser.add_argument("--min-maf", type=float, default=0.01)
    parser.add_argument("--max-loci", type=int, default=0)
    return parser.parse_args()


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else path.open()


def finite_float(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def parse_chrom(value):
    try:
        chrom = int(str(value).removeprefix("chr"))
    except ValueError:
        return None
    return chrom if 1 <= chrom <= 22 else None


def is_snv_pair(a1, a2):
    return a1 in BASES and a2 in BASES and a1 != a2


def is_palindromic(a1, a2):
    return {a1, a2} in ({"A", "T"}, {"C", "G"})


def allele_orientation(source_a1, source_a2, target_a1, target_a2):
    """Return (sign, complemented), or None when the pairs are incompatible."""
    if source_a1 == target_a1 and source_a2 == target_a2:
        return 1, 0
    if source_a1 == target_a2 and source_a2 == target_a1:
        return -1, 0
    comp_a1, comp_a2 = COMPLEMENT[source_a1], COMPLEMENT[source_a2]
    if comp_a1 == target_a1 and comp_a2 == target_a2:
        return 1, 1
    if comp_a1 == target_a2 and comp_a2 == target_a1:
        return -1, 1
    return None


def p_from_z(z):
    absolute = abs(z)
    if absolute < 37:
        p_value = math.erfc(absolute / math.sqrt(2))
        return max(p_value, 1e-300), -math.log10(p_value)
    # Stable two-sided normal-tail approximation for extreme Z scores.
    inverse_square = 1 / (absolute * absolute)
    correction = 1 - inverse_square + 3 * inverse_square * inverse_square
    log_p = (
        math.log(2)
        - 0.5 * absolute * absolute
        - math.log(absolute)
        - 0.5 * math.log(2 * math.pi)
        + math.log(correction)
    )
    log10p = -log_p / math.log(10)
    return 10 ** (-min(log10p, 300)), log10p


def read_candidate_rows(path, expected_n, qc):
    rows = {}
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"SNP", "A1", "A2", "Z", "N"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"Missing candidate columns: {sorted(missing)}")
        for row in reader:
            variant_id = row["SNP"]
            a1, a2 = row["A1"].upper(), row["A2"].upper()
            z, n = finite_float(row["Z"]), finite_float(row["N"])
            if z is None or n is None or n <= 0 or not is_snv_pair(a1, a2):
                qc["bad_candidate_row"] += 1
                continue
            if n != expected_n:
                qc["candidate_unexpected_n"] += 1
                continue
            if is_palindromic(a1, a2):
                qc["candidate_palindromic_excluded"] += 1
                continue
            if variant_id in rows:
                qc["duplicate_candidate_id"] += 1
                if abs(z) <= abs(rows[variant_id][2]):
                    continue
            rows[variant_id] = (a1, a2, z, n)
    qc["candidate_rows_after_basic_qc"] = len(rows)
    return rows


def map_candidates(candidate_rows, snp_info, min_maf, qc):
    candidates = []
    seen = set()
    with snp_info.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"Chrom", "ID", "PhysPos", "A1", "A2", "A1Freq"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"Missing snp.info columns: {sorted(missing)}")
        for row in reader:
            variant_id = row["ID"]
            source = candidate_rows.get(variant_id)
            if source is None:
                continue
            if variant_id in seen:
                qc["duplicate_candidate_reference_id"] += 1
                continue
            seen.add(variant_id)
            chrom = parse_chrom(row["Chrom"])
            position = finite_float(row["PhysPos"])
            frequency = finite_float(row["A1Freq"])
            ref_a1, ref_a2 = row["A1"].upper(), row["A2"].upper()
            if chrom is None or position is None or position <= 0 or frequency is None:
                qc["candidate_bad_reference_metadata"] += 1
                continue
            position = int(position)
            if chrom == 6 and 25_000_000 <= position <= 34_000_000:
                qc["candidate_mhc_excluded"] += 1
                continue
            maf = min(frequency, 1 - frequency)
            if maf < min_maf or not is_snv_pair(ref_a1, ref_a2):
                qc["candidate_reference_qc_excluded"] += 1
                continue
            source_a1, source_a2, z, n = source
            if allele_orientation(source_a1, source_a2, ref_a1, ref_a2) is None:
                qc["candidate_allele_mismatch"] += 1
                continue
            p_value, log10p = p_from_z(z)
            candidates.append(
                Candidate(
                    variant_id, source_a1, source_a2, z, n,
                    chrom, position, log10p, p_value
                )
            )
    qc["candidate_not_in_hg38_reference"] = len(candidate_rows) - len(seen)
    qc["mapped_genome_wide_significant_candidates"] = len(candidates)
    return candidates


def select_loci(trait, candidates, window_bp, max_loci):
    independent = []
    windows = defaultdict(list)
    for candidate in sorted(candidates, key=lambda item: (-item.log10p, item.chrom, item.position)):
        if any(start <= candidate.position <= end for start, end in windows[candidate.chrom]):
            continue
        independent.append(candidate)
        windows[candidate.chrom].append(
            (max(1, candidate.position - window_bp), candidate.position + window_bp)
        )

    groups = []
    for chrom in sorted({lead.chrom for lead in independent}):
        current = None
        for lead in sorted((x for x in independent if x.chrom == chrom), key=lambda x: x.position):
            start, end = max(1, lead.position - window_bp), lead.position + window_bp
            if current is None:
                current = {"chrom": chrom, "start": start, "end": end, "leads": [lead]}
                continue
            merged_end = max(current["end"], end)
            if start <= current["end"] and merged_end - current["start"] <= 4 * window_bp:
                current["end"] = merged_end
                current["leads"].append(lead)
                continue
            if start <= current["end"]:
                boundary = (current["leads"][-1].position + lead.position) // 2
                current["end"] = boundary
                start = boundary + 1
            groups.append(current)
            current = {"chrom": chrom, "start": start, "end": end, "leads": [lead]}
        if current is not None:
            groups.append(current)

    loci = []
    for group in groups:
        lead = max(group["leads"], key=lambda item: item.log10p)
        locus_id = f"{trait}_chr{group['chrom']}_{group['start']}_{group['end']}"
        loci.append(Locus(trait, group["chrom"], group["start"], group["end"], lead, locus_id))
    if max_loci:
        loci = sorted(loci, key=lambda item: item.lead.log10p, reverse=True)[:max_loci]
    return sorted(loci, key=lambda item: (item.chrom, item.start))


class LocusIndex:
    def __init__(self, loci):
        self.by_chrom = defaultdict(list)
        self.starts = {}
        for locus in loci:
            self.by_chrom[locus.chrom].append(locus)
        for chrom, chrom_loci in self.by_chrom.items():
            chrom_loci.sort(key=lambda item: item.start)
            self.starts[chrom] = [item.start for item in chrom_loci]

    def find(self, chrom, position):
        starts = self.starts.get(chrom)
        if not starts:
            return None
        offset = bisect_right(starts, position) - 1
        if offset < 0:
            return None
        locus = self.by_chrom[chrom][offset]
        return locus if position <= locus.end else None


def load_locus_reference(snp_info, index, min_maf, qc):
    records = {}
    ambiguous = set()
    with snp_info.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            chrom = parse_chrom(row["Chrom"])
            position = finite_float(row["PhysPos"])
            frequency = finite_float(row["A1Freq"])
            if chrom is None or position is None or frequency is None:
                continue
            position = int(position)
            locus = index.find(chrom, position)
            if locus is None:
                continue
            variant_id = row["ID"]
            a1, a2 = row["A1"].upper(), row["A2"].upper()
            maf = min(frequency, 1 - frequency)
            if maf < min_maf or not is_snv_pair(a1, a2):
                qc["reference_qc_excluded"] += 1
                continue
            if variant_id in records:
                records.pop(variant_id, None)
                ambiguous.add(variant_id)
                qc["duplicate_reference_id"] += 1
                continue
            if variant_id not in ambiguous:
                records[variant_id] = (locus, chrom, position, a1, a2, maf)
    qc["hg38_reference_variants_in_loci"] = len(records)
    return records


def intersect_ld_panel(ld_prefix_pattern, index, reference, qc):
    result = {}
    seen = set()
    for chrom in sorted(index.by_chrom):
        bim = Path(ld_prefix_pattern.format(chrom=chrom) + ".bim")
        if not bim.is_file():
            raise SystemExit(f"Missing LD BIM: {bim}")
        with bim.open() as handle:
            for order, line in enumerate(handle):
                fields = line.split()
                if len(fields) < 6:
                    raise SystemExit(f"Malformed BIM row: {line.rstrip()}")
                variant_id = fields[1]
                ref = reference.get(variant_id)
                if ref is None:
                    continue
                locus, ref_chrom, ref_pos, ref_a1, ref_a2, maf = ref
                position = int(fields[3])
                ld_a1, ld_a2 = fields[4].upper(), fields[5].upper()
                if chrom != ref_chrom or position != ref_pos:
                    qc["ld_coordinate_mismatch"] += 1
                    continue
                if not is_snv_pair(ld_a1, ld_a2):
                    qc["ld_non_snv"] += 1
                    continue
                if allele_orientation(ref_a1, ref_a2, ld_a1, ld_a2) is None:
                    qc["ld_reference_allele_mismatch"] += 1
                    continue
                if variant_id in seen:
                    result.pop(variant_id, None)
                    qc["duplicate_ld_id"] += 1
                    continue
                seen.add(variant_id)
                result[variant_id] = (locus, chrom, position, ld_a1, ld_a2, maf, order)
    qc["hg38_reference_and_ld_variants_in_loci"] = len(result)
    return result


def collect_sumstats(args, ld_records, qc):
    retained = defaultdict(dict)
    with open_text(args.sumstats) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"SNP", "A1", "A2", "Z", "N"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"Missing sumstat columns: {sorted(missing)}")
        for row in reader:
            qc["source_rows"] += 1
            variant_id = row["SNP"]
            record = ld_records.get(variant_id)
            if record is None:
                continue
            source_a1, source_a2 = row["A1"].upper(), row["A2"].upper()
            z, n = finite_float(row["Z"]), finite_float(row["N"])
            if z is None or n is None or n != args.expected_n or not is_snv_pair(source_a1, source_a2):
                qc["bad_locus_sumstat_row"] += 1
                continue
            if is_palindromic(source_a1, source_a2):
                qc["palindromic_excluded"] += 1
                continue
            locus, chrom, position, ld_a1, ld_a2, maf, order = record
            orientation = allele_orientation(source_a1, source_a2, ld_a1, ld_a2)
            if orientation is None:
                qc["sumstat_ld_allele_mismatch"] += 1
                continue
            sign, complemented = orientation
            oriented_z = sign * z
            standard_error = 1 / math.sqrt(n)
            p_value, log10p = p_from_z(z)
            if variant_id in retained[locus.locus_id]:
                qc["duplicate_sumstat_id"] += 1
                continue
            retained[locus.locus_id][variant_id] = {
                "rsid": variant_id,
                "chromosome": chrom,
                "position": position,
                "allele1": ld_a1,
                "allele2": ld_a2,
                "maf": maf,
                "beta": oriented_z * standard_error,
                "se": standard_error,
                "p": p_value,
                "n": n,
                "z": oriented_z,
                "info": "NA",
                "effect_allele_frequency": "NA",
                "source_allele1": source_a1,
                "source_allele0": source_a2,
                "source_id": variant_id,
                "beta_flipped": int(sign == -1),
                "strand_complemented": complemented,
                "source_log10p": log10p,
                "effect_scale": "standardized_z_over_sqrt_n",
                "_order": order,
            }
    qc["retained_observed_variants"] = sum(len(values) for values in retained.values())
    return {
        locus_id: sorted(values.values(), key=lambda row: row["_order"])
        for locus_id, values in retained.items()
    }


def write_outputs(args, loci, variants, qc):
    loci_root = args.output_root / "loci"
    manifest_root = args.output_root / "trait_manifests"
    qc_root = args.output_root / "qc"
    for path in (loci_root, manifest_root, qc_root):
        path.mkdir(parents=True, exist_ok=True)
    fields = [
        "rsid", "chromosome", "position", "allele1", "allele2", "maf",
        "beta", "se", "p", "n", "z", "info", "effect_allele_frequency",
        "source_allele1", "source_allele0", "source_id", "beta_flipped",
        "strand_complemented", "source_log10p", "effect_scale",
    ]
    manifest_fields = [
        "trait", "locus_id", "chrom", "start", "end", "lead_variant",
        "lead_position", "lead_p", "lead_log10p", "n_variants_raw",
    ]
    manifest_path = manifest_root / f"{args.trait}.tsv"
    with manifest_path.open("w", newline="") as handle:
        manifest = csv.DictWriter(handle, fieldnames=manifest_fields, delimiter="\t", lineterminator="\n")
        manifest.writeheader()
        for locus in loci:
            rows = variants.get(locus.locus_id, [])
            locus_dir = loci_root / locus.locus_id
            locus_dir.mkdir(parents=True, exist_ok=True)
            with (locus_dir / "summary.raw.tsv").open("w", newline="") as summary_handle:
                writer = csv.DictWriter(summary_handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows({key: row[key] for key in fields} for row in rows)
            with (locus_dir / "variants.extract").open("w") as extract_handle:
                for row in rows:
                    extract_handle.write(f"{row['rsid']}\n")
            manifest.writerow({
                "trait": args.trait,
                "locus_id": locus.locus_id,
                "chrom": locus.chrom,
                "start": locus.start,
                "end": locus.end,
                "lead_variant": locus.lead.variant_id,
                "lead_position": locus.lead.position,
                "lead_p": locus.lead.p_value,
                "lead_log10p": locus.lead.log10p,
                "n_variants_raw": len(rows),
            })
    qc["selected_loci"] = len(loci)
    qc["expected_sample_size"] = int(args.expected_n)
    with (qc_root / f"{args.trait}.prepare.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "count"])
        for metric in sorted(qc):
            writer.writerow([metric, qc[metric]])


def main():
    args = parse_args()
    if "{chrom}" not in args.ld_prefix_pattern:
        raise SystemExit("--ld-prefix-pattern must contain {chrom}")
    qc = Counter()
    candidate_rows = read_candidate_rows(args.candidate_file, args.expected_n, qc)
    candidates = map_candidates(candidate_rows, args.snp_info, args.min_maf, qc)
    loci = select_loci(args.trait, candidates, args.window_bp, args.max_loci)
    if not loci:
        write_outputs(args, [], {}, qc)
        print(f"Prepared {args.trait}: no eligible genome-wide significant loci")
        return
    index = LocusIndex(loci)
    reference = load_locus_reference(args.snp_info, index, args.min_maf, qc)
    ld_records = intersect_ld_panel(args.ld_prefix_pattern, index, reference, qc)
    variants = collect_sumstats(args, ld_records, qc)
    write_outputs(args, loci, variants, qc)
    print(
        f"Prepared {args.trait}: {len(loci)} loci, "
        f"{qc['retained_observed_variants']} allele-matched variants"
    )


if __name__ == "__main__":
    main()
