#!/usr/bin/env python3
"""Audit all regional PIPs and project genetic mass into frozen base modules.

Preparation only: no enrichment P values, FDR or LD-independence claims.
Outputs are new, exclusive-created files; source networks remain read-only.
"""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd


CELLS = ("K562", "GM12878", "HepG2")
METHODS = {"FINEMAP": "finemap_pip", "GCTB": "gctb_PIP"}
GCTB_FLAGS = (
    "gctb_rhat_flag", "gctb_rhat_missing_or_nonfinite", "gctb_pip_invalid",
    "gctb_skeptical", "cross_reference_af_difference_gt01",
)
COMMON_FLAGS = (
    "normalized_duplicate_key", "finemap_duplicate_key", "low_ld_mac_lt20",
)
FIELDS = [
    "variant_key", "rsid", "locus_id", "oversized", "hg38_chrom", "hg38_pos",
    "ref", "alt", "maf", "gwas_beta_alt", "reference_status",
    "gctb_match_status", *COMMON_FLAGS, *GCTB_FLAGS, *METHODS.values(),
]


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(2**20), b""):
            digest.update(block)
    return digest.hexdigest()


def dump(path, value):
    with Path(path).open("x") as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write("\n")


def merged(rows):
    result = []
    for start, end in sorted(rows):
        if not 0 <= start < end:
            raise ValueError((start, end))
        if result and start <= result[-1][1]:
            result[-1][1] = max(result[-1][1], end)
        else:
            result.append([start, end])
    return np.asarray(result, dtype=np.int64).reshape(-1, 2)


def overlap_mask(intervals, starts, ends):
    """Intersect merged half-open intervals and variable-length REF spans."""
    if not len(intervals):
        return np.zeros(len(starts), dtype=bool)
    idx = np.searchsorted(intervals[:, 0], ends, side="left") - 1
    return (idx >= 0) & (intervals[np.maximum(idx, 0), 1] > starts)


def classify(frame, saturated):
    """Return raw PIP states and QC masks; never coerce absent PIP to zero."""
    for column in (*COMMON_FLAGS, *GCTB_FLAGS, "oversized"):
        if not frame[column].isin(("True", "False")).all():
            raise ValueError("Missing/invalid boolean: " + column)
    common = {
        "reference_or_key": ~frame.reference_status.eq("reference_validated_normalized")
        | frame.variant_key.eq(""),
        **{name: frame[name].eq("True") for name in COMMON_FLAGS},
    }
    result = {}
    for method, column in METHODS.items():
        raw = frame[column]
        values = pd.to_numeric(raw, errors="coerce")
        missing = raw.isin(("", "NA", "NaN", "nan", "None"))
        valid = values.between(0, 1) & np.isfinite(values)
        state = pd.Series("invalid", index=frame.index)
        state.loc[missing] = "missing"
        state.loc[valid & values.eq(0)] = "zero"
        state.loc[valid & values.gt(0)] = "positive"
        reasons = {**common, "missing_pip": missing, "invalid_pip": ~missing & ~valid}
        if method == "FINEMAP":
            reasons["kmax10_saturation"] = frame.locus_id.isin(saturated)
        else:
            reasons["not_exact_allele_match"] = ~frame.gctb_match_status.eq(
                "exact_hg38_allele_pair"
            )
            reasons.update({name: frame[name].eq("True") for name in GCTB_FLAGS})
        text = pd.Series("", index=frame.index)
        for name, mask in reasons.items():
            text.loc[mask] = text.loc[mask] + name + ";"
        eligible = text.eq("")
        result[method] = {
            "raw": raw, "values": values, "state": state,
            "reasons": text.str.rstrip(";"), "eligible": eligible,
            "eligible_pip": values.where(eligible),
        }
    return result


class ProgramIndex:
    """Preserve overlapping programs while deduplicating within a program."""

    def __init__(self, frame):
        self.rows = {}
        for chrom, group in frame.groupby("chrom", sort=False):
            group = group.sort_values(["start", "end"], kind="stable")
            self.rows[chrom] = (
                group.start.to_numpy(dtype=int), group.end.to_numpy(dtype=int),
                group[["cell", "human_program_id"]].to_numpy(),
                np.maximum.accumulate(group.end.to_numpy(dtype=int)),
            )

    def query(self, chrom, start, end):
        if chrom not in self.rows:
            return set()
        starts, ends, labels, maximum = self.rows[chrom]
        left = np.searchsorted(maximum, start, side="right")
        right = np.searchsorted(starts, end, side="left")
        return {tuple(label) for label in labels[left:right][ends[left:right] > start]}

    def candidates(self, chrom, starts, ends):
        if chrom not in self.rows:
            return np.zeros(len(starts), dtype=bool)
        first, _, _, maximum = self.rows[chrom]
        left = np.searchsorted(maximum, starts, side="right")
        right = np.searchsorted(first, ends, side="left")
        return left < right


def main(args):
    from pyfaidx import Fasta

    args.out.mkdir(parents=True, exist_ok=False)
    locus = pd.read_csv(args.panel / "locus_qc.tsv", sep="\t", dtype=str,
                        keep_default_na=False)
    saturated = set(locus.loc[locus.kmax10_saturation_screen.eq("True"), "locus_id"])
    modules = pd.read_csv(args.base / "modules.tsv", sep="\t", keep_default_na=False)
    tracks = pd.read_csv(args.base / "program_tracks.tsv.gz", sep="\t")
    index = ProgramIndex(tracks)
    receipt = json.loads((args.base / "dnase_receipt.json").read_text())
    dnase, receipts = {}, []
    for cell in CELLS:
        data = defaultdict(list)
        for item in receipt["files"]:
            if item["cell"] != cell:
                continue
            path = Path(item["path"])
            digest = sha(path)
            if digest != item["sha256"]:
                raise ValueError("DNase checksum changed: " + str(path))
            receipts.append({"path": str(path), "sha256": digest})
            with gzip.open(path, "rt") as handle:
                for line in handle:
                    if line.startswith(("#", "track", "browser")):
                        continue
                    fields = line.split("\t")
                    data[fields[0]].append((int(fields[1]), int(fields[2])))
        if not data:
            raise ValueError("No DNase background: " + cell)
        dnase[cell] = {chrom: merged(rows) for chrom, rows in data.items()}
    legacy = pd.read_csv(args.ld, sep="\t", dtype={"chrom": str})
    legacy = legacy.loc[legacy.threshold.eq(.1)]
    if legacy.locus_id.duplicated().any():
        raise ValueError("Ambiguous legacy locus-to-unit map")
    legacy_map = legacy.set_index("locus_id").unit_id.to_dict()
    ld_audit = locus.copy()
    ld_audit["legacy_unit_id"] = ld_audit.locus_id.map(legacy_map).fillna("")
    ld_audit["ld_coverage_status"] = np.where(
        ld_audit.legacy_unit_id.eq(""), "no_legacy_unit",
        "legacy_target_only_not_allqc_validated",
    )
    ld_audit.to_csv(args.out / "ld_coverage.tsv", sep="\t", index=False)
    regions = {}
    for name in locus.locus_id:
        match = re.fullmatch(r"MCHclump_chr([0-9]+)_([0-9]+)_([0-9]+)", name)
        if not match:
            raise ValueError("Unexpected MCH region ID: " + name)
        chrom, start, end = match.groups()
        regions[name] = ("chr" + chrom, int(start) - 1, int(end))

    denominator = defaultdict(lambda: {"variants": 0, "zero_pip_variants": 0,
                                        "pip_mass": 0.0, "loci": set()})
    masses = defaultdict(lambda: {"variants": 0, "zero_pip_variants": 0,
                                  "pip_mass": 0.0})
    counts, reason_counts, pip_states = Counter(), Counter(), Counter()
    sequence_status = Counter()
    input_path = args.panel / "finemap_gctb_all.tsv.gz"
    cached = []
    seen = set()
    with gzip.open(args.out / "pip_audit.tsv.gz", "xt") as audit_handle:
        first = True
        for frame in pd.read_csv(input_path, sep="\t", usecols=FIELDS, dtype=str,
                                 keep_default_na=False, chunksize=100000):
            counts["input_rows"] += len(frame)
            state = classify(frame, saturated)
            # Refuse undetected duplicate canonical keys, rather than double count.
            check = frame.loc[frame.variant_key.ne("") &
                              frame.normalized_duplicate_key.eq("False") &
                              frame.finemap_duplicate_key.eq("False"), "variant_key"]
            if check.duplicated().any() or seen.intersection(check):
                raise ValueError("Unflagged repeated canonical variant key")
            seen.update(check)
            audit = frame[["variant_key", "locus_id", "oversized"]].copy()
            any_eligible = pd.Series(False, index=frame.index)
            ordinary = frame.oversized.eq("False")
            snv = frame.ref.str.fullmatch("[ACGT]") & frame.alt.str.fullmatch("[ACGT]")
            for method, values in state.items():
                audit[method + "_raw_pip"] = values["raw"]
                audit[method + "_pip_state"] = values["state"]
                audit[method + "_qc_exclusions"] = values["reasons"]
                audit[method + "_eligible_pip"] = values["eligible_pip"]
                any_eligible |= values["eligible"]
                pip_states.update({method + ":" + key: int(n)
                                   for key, n in values["state"].value_counts().items()})
                for reason in values["reasons"]:
                    reason_counts.update(method + ":" + x for x in reason.split(";") if x)
                for size, mask in (("ordinary", ordinary), ("oversized", ~ordinary)):
                    for kind, variant_mask in (("all", mask), ("SNV", mask & snv)):
                        use = values["eligible"] & variant_mask
                        stat = denominator[method, size, kind]
                        stat["variants"] += int(use.sum())
                        stat["zero_pip_variants"] += int((use & values["values"].eq(0)).sum())
                        stat["pip_mass"] += float(values["values"][use].sum())
                        stat["loci"].update(frame.loc[use, "locus_id"])
            audit.to_csv(audit_handle, sep="\t", index=False, header=first, na_rep="")
            first = False
            accessible = {cell: pd.Series(False, index=frame.index) for cell in CELLS}
            for chrom, part in frame.groupby("hg38_chrom", sort=False):
                chrom = "chr" + chrom.removeprefix("chr")
                start = part.hg38_pos.to_numpy(dtype=int) - 1
                end = start + part.ref.str.len().to_numpy()
                for cell in CELLS:
                    accessible[cell].loc[part.index] = overlap_mask(
                        dnase[cell].get(chrom, np.empty((0, 2), dtype=int)), start, end
                    )
                possible = index.candidates(chrom, start, end)
                for idx, a, b in zip(part.index[possible], start[possible], end[possible]):
                    if not any_eligible.loc[idx]:
                        continue
                    row = frame.loc[idx]
                    region_chrom, region_start, region_end = regions[row.locus_id]
                    if not (chrom == region_chrom and region_start <= a < region_end):
                        raise ValueError("Variant outside original region")
                    for cell, program in index.query(chrom, a, b):
                        for method, values in state.items():
                            if not values["eligible"].loc[idx]:
                                continue
                            pip = float(values["values"].loc[idx])
                            size = "ordinary" if ordinary.loc[idx] else "oversized"
                            for kind in ("all", "SNV") if snv.loc[idx] else ("all",):
                                stat = masses[cell, program, method, size, kind, row.locus_id]
                                stat["variants"] += 1
                                stat["zero_pip_variants"] += int(pip == 0)
                                stat["pip_mass"] += pip
            for cell, mask in accessible.items():
                for method, values in state.items():
                    use = values["eligible"] & ordinary & snv & mask
                    counts[cell + ":" + method + ":accessible_qc_snvs"] += int(use.sum())
            cache_mask = any_eligible & ordinary & snv & pd.concat(accessible, axis=1).any(axis=1)
            cache = frame.loc[cache_mask, ["variant_key", "rsid", "locus_id", "hg38_chrom",
                                          "hg38_pos", "ref", "alt", "maf", "gwas_beta_alt"]].copy()
            for method, values in state.items():
                cache[method + "_eligible_pip"] = values["eligible_pip"].loc[cache.index]
                cache[method + "_qc_eligible"] = values["eligible"].loc[cache.index]
            for cell, mask in accessible.items():
                cache[cell + "_accessible"] = mask.loc[cache.index]
            cache["legacy_unit_id"] = cache.locus_id.map(legacy_map).fillna("")
            cached.append(cache)
            print(json.dumps({"rows_scanned": counts["input_rows"],
                              "cached_this_chunk": len(cache)}), flush=True)

    pd.DataFrame([{**dict(zip(("method", "region_class", "variant_class"), key)),
                   **{k: len(v) if isinstance(v, set) else v for k, v in stat.items()}}
                  for key, stat in denominator.items()]).to_csv(
                      args.out / "denominators.tsv", sep="\t", index=False)
    contributions = [{**dict(zip(("cell", "human_program_id", "method", "region_class",
                                  "variant_class", "locus_id"), key)), **stat}
                     for key, stat in masses.items()]
    pd.DataFrame(contributions, columns=["cell", "human_program_id", "method", "region_class",
                                        "variant_class", "locus_id", "variants",
                                        "zero_pip_variants", "pip_mass"]).to_csv(
        args.out / "program_locus_mass.tsv.gz", sep="\t", index=False)
    totals = defaultdict(lambda: {"variants": 0, "zero_pip_variants": 0, "pip_mass": 0.0,
                                  "contributing_loci": 0, "dominant_locus_mass": 0.0,
                                  "dominant_locus": ""})
    for key, stat in masses.items():
        total = totals[key[:5]]
        for name in ("variants", "zero_pip_variants", "pip_mass"):
            total[name] += stat[name]
        total["contributing_loci"] += int(stat["pip_mass"] > 0)
        if stat["pip_mass"] > total["dominant_locus_mass"]:
            total["dominant_locus_mass"] = stat["pip_mass"]
            total["dominant_locus"] = key[5]
    results = []
    for module in modules.to_dict("records"):
        for method in METHODS:
            for size in ("ordinary", "oversized"):
                for kind in ("all", "SNV"):
                    total = totals[module["cell"], module["human_program_id"], method, size, kind]
                    results.append({**module, "method": method, "region_class": size,
                                    "variant_class": kind, **total,
                                    "dominant_locus_share": total["dominant_locus_mass"] /
                                    total["pip_mass"] if total["pip_mass"] > 0 else np.nan})
    pd.DataFrame(results).to_csv(args.out / "all_module_genetic_mass.tsv.gz", sep="\t",
                               index=False, na_rep="")
    cache = pd.concat(cached, ignore_index=True)
    if cache.variant_key.duplicated().any():
        raise ValueError("Cache repeated variants")
    # Use a fixed flank long enough for every frozen program motif and GC51.
    from run_motif_perturbation_pilot import load_pwms
    programs = pd.read_csv(args.base / "programs.tsv", sep="\t", keep_default_na=False)
    motif_ids = {x for value in programs.motif_ids for x in value.split(";") if x}
    pwms = load_pwms(args.pfms, motif_ids)
    flank = max(50, max(map(len, pwms.values())))
    fasta = Fasta(str(args.fasta), as_raw=True, sequence_always_upper=True, rebuild=False)
    statuses, gcs = [], []
    with gzip.open(args.out / "sequences.tsv.gz", "xt") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["variant_key", "sequence"])
        for row in cache.itertuples(index=False):
            chrom = "chr" + str(row.hg38_chrom).removeprefix("chr")
            point = int(row.hg38_pos) - 1
            sequence = str(fasta[chrom][max(0, point - flank):point + flank + 1])
            if point < flank or len(sequence) != 2 * flank + 1:
                status = "sequence_boundary"
            elif sequence[flank] != row.ref:
                raise ValueError("Normalized REF/FASTA mismatch: " + row.variant_key)
            elif set(sequence) - set("ACGT"):
                status = "sequence_ambiguous"
            else:
                status = "scoreable"
                writer.writerow([row.variant_key, sequence])
            gc51 = sequence[flank - 25:flank + 26] if status == "scoreable" else ""
            gcs.append((gc51.count("G") + gc51.count("C")) / 51 if gc51 else np.nan)
            statuses.append(status)
            sequence_status[status] += 1
    fasta.close()
    cache["sequence_status"], cache["gc51"] = statuses, gcs
    cache.to_csv(args.out / "accessible_qc_snvs.tsv.gz", sep="\t", index=False, na_rep="")
    input_paths = [input_path, args.panel / "locus_qc.tsv", args.panel / "summary.json",
                   args.base / "modules.tsv", args.base / "program_tracks.tsv.gz",
                   args.base / "programs.tsv", args.base / "input_manifest.json",
                   args.base / "dnase_receipt.json", args.ld, args.pfms]
    dump(args.out / "input_manifest.json", {
        "inputs": [{"path": str(p), "bytes": p.stat().st_size, "sha256": sha(p)}
                   for p in input_paths],
        "dnase_verified": receipts, "dnase_audit_warnings": receipt,
        "fasta": {"path": str(args.fasta), "bytes": args.fasta.stat().st_size,
                  "fai_sha256": sha(str(args.fasta) + ".fai"),
                  "whole_fasta_sha256": "not_recomputed; scoreable_REF_checked"},
        "code": {"prepare": sha(__file__), "motif_scoring": sha(
            Path(__file__).with_name("run_motif_perturbation_pilot.py"))},
    })
    dump(args.out / "summary.json", {
        "trait": "MCH", "stage": "allqc_preparation_and_descriptive_projection_complete",
        "counts": dict(counts), "pip_states": dict(pip_states),
        "nonexclusive_qc_exclusion_counts": dict(reason_counts),
        "module_rows": len(modules), "nonempty_module_rows": int((modules.base_edges > 0).sum()),
        "cache_variants": len(cache), "sequence_status": dict(sequence_status),
        "motif_profiles": len(motif_ids), "flank": flank,
        "loci": len(locus), "loci_without_legacy_ld": ld_audit.loc[
            ld_audit.legacy_unit_id.eq(""), "locus_id"].tolist(),
        "allqc_ld_validated": False, "biological_exchangeability_validated": False,
        "enrichment_test_performed": False, "pip_cutoff": None,
        "claims": "Descriptive genetic mass and QC denominators only; not causal enrichment.",
    })
    outputs = {p.name: sha(p) for p in sorted(args.out.iterdir()) if p.is_file()}
    dump(args.out / "COMPLETE.json", {"outputs_sha256": outputs})
    print("ALLQC_PREPARATION_COMPLETE", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("panel", "base", "ld", "pfms", "fasta", "out"):
        parser.add_argument("--" + option, required=True, type=Path)
    main(parser.parse_args())
