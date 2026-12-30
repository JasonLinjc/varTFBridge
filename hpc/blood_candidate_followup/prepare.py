#!/usr/bin/env python3
"""Prepare raw blood GWAS inputs and prespecified candidate loci in hg38.

Pipeline TSVs are machine-readable intermediates. Preserve original marginal
beta/SE, record source N, and use the project's fixed analysis N=408112.
"""

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

TRAIT_MAP = {
    "MCH": ["mean_corpuscular_hemoglobin"],
    "RBCDW": ["red_cell_distribution_width"],
    "Lymphocyte": ["lymphocyte_count"],
    "RP": ["reticulocyte_percentage"],
    # Historical HC/HP labels conflict; test both explicit phenotypes.
    "HC": ["hemoglobin", "hematocrit"],
    "MSCV": ["mean_sphered_cell_volume"],
    "MCV": ["mean_corpuscular_volume"],
    "LP": ["lymphocyte_percentage"],
    "RBC": ["red_blood_cell_count"],
}
BASES = set("ACGT")
COMP = str.maketrans("ACGT", "TGCA")
MANIFEST_FIELDS = ["trait", "locus_id", "chrom", "start", "end", "lead_variant",
                   "lead_position", "lead_p", "lead_log10p", "n_variants_raw"]


def read_tsv(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def orientation(a1, a2, b1, b2):
    if (a1, a2) == (b1, b2):
        return 1
    if (a1, a2) == (b2, b1):
        return -1
    if (a1.translate(COMP), a2.translate(COMP)) == (b1, b2):
        return 1
    if (a1.translate(COMP), a2.translate(COMP)) == (b2, b1):
        return -1
    return None


def frequency_orientation(a1, a2, b1, b2, source_freq, target_freq):
    """Resolve palindromes only if exactly one orientation passes AF QC."""
    sign = orientation(a1, a2, b1, b2)
    if sign is None:
        return None
    if {a1, a2} in ({"A", "T"}, {"C", "G"}):
        candidates = [s for s in (1, -1)
                      if abs((source_freq if s == 1 else 1-source_freq)-target_freq) < 0.1]
        return candidates[0] if len(candidates) == 1 else None
    return sign if abs((source_freq if sign == 1 else 1-source_freq)-target_freq) < 0.1 else None


def rejection(row, allow_palindromic=False):
    try:
        chrom, pos = int(row["CHR"]), int(row["BP"])
        freq, beta, se, info, p = (float(row[k]) for k in ("A1FREQ", "BETA", "SE", "INFO", "P_BOLT_LMM"))
    except (ValueError, KeyError):
        return "invalid_numeric"
    if not all(math.isfinite(x) for x in (freq, beta, se, info, p)) or se <= 0 or not 0 <= p <= 1:
        return "invalid_numeric"
    if not 1 <= chrom <= 22:
        return "non_autosome"
    if chrom == 6 and 28_477_797 <= pos <= 33_448_354:
        return "mhc_hg19"
    a1, a2 = row["ALLELE1"].upper(), row["ALLELE0"].upper()
    if a1 not in BASES or a2 not in BASES or a1 == a2:
        return "non_snv"
    if not allow_palindromic and {a1, a2} in ({"A", "T"}, {"C", "G"}):
        return "palindromic"
    if info <= 0.9:
        return "info_le_0.9"
    if not 0.01 < freq < 0.99:
        return "maf_le_0.01"
    return ""


def prepare_reference(args):
    panel = read_tsv(args.panel)
    wanted = {r["variant_id"] for r in panel}
    if len(wanted) != 13:
        raise SystemExit("Expected 13 unique prioritized variants")
    targets = {}
    with args.snp_info.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["ID"] in wanted:
                if row["ID"] in targets:
                    raise SystemExit("Duplicate target in eigen reference")
                targets[row["ID"]] = row
    if set(targets) != wanted or any(int(r["PhysPos"]) <= 0 for r in targets.values()):
        raise SystemExit(f"Missing/unmapped targets: {wanted - set(targets)}")
    loci = []
    for row in panel:
        target = targets[row["variant_id"]]
        chrom, pos = int(target["Chrom"]), int(target["PhysPos"])
        for trait in TRAIT_MAP[row["top_trait"]]:
            loci.append(dict(trait=trait, locus_id=f"{trait}_{row['variant_id']}_hg38",
                             chrom=chrom, start=max(1, pos-args.window_bp), end=pos+args.window_bp,
                             lead_variant=row["variant_id"], lead_position=pos,
                             legacy_trait=row["top_trait"]))
    by_chrom = defaultdict(list)
    for locus in loci:
        by_chrom[locus["chrom"]].append(locus)
    records = {}
    with args.snp_info.open() as h38, args.hg19_snp_info.open() as h19:
        reader = csv.DictReader(h38, delimiter="\t")
        header19 = h19.readline().split()
        for row in reader:
            line19 = h19.readline().split()
            old = dict(zip(header19, line19))
            if old.get("ID") != row["ID"]:
                raise SystemExit("hg19/hg38 eigen reference order mismatch")
            chrom, pos = int(row["Chrom"]), int(row["PhysPos"])
            hits = [x["locus_id"] for x in by_chrom[chrom] if x["start"] <= pos <= x["end"]]
            if not hits:
                continue
            a1, a2 = row["A1"], row["A2"]
            if a1 not in BASES or a2 not in BASES:
                continue
            if row["ID"] in records:
                raise SystemExit("Duplicate locus reference rsID")
            records[row["ID"]] = dict(rsid=row["ID"], chrom=chrom, position=pos,
                hg19_position=int(old["PhysPos"]), ref_a1=a1, ref_a2=a2, ref_a1freq=float(row["A1Freq"]),
                locus_ids=";".join(hits))
        if h19.readline():
            raise SystemExit("hg19 reference has extra rows")
    matched = {}
    for chrom in sorted(by_chrom):
        path = Path(args.ld_pattern.format(chrom=chrom) + ".bim")
        with path.open() as handle:
            for order, line in enumerate(handle):
                c, rsid, cm, pos, a1, a2 = line.split()
                r = records.get(rsid)
                if r is None or int(c) != r["chrom"] or int(pos) != r["position"]:
                    continue
                if orientation(r["ref_a1"], r["ref_a2"], a1, a2) is None:
                    continue
                if rsid in matched:
                    raise SystemExit(f"Duplicate PLINK rsID: {rsid}")
                ref_sign = orientation(r["ref_a1"], r["ref_a2"], a1, a2)
                matched[rsid] = dict(r, ld_a1=a1, ld_a2=a2, ld_order=order,
                                    ld_oriented_eigen_freq=r["ref_a1freq"] if ref_sign==1 else 1-r["ref_a1freq"])
    meta = args.output_root / "run_metadata"
    meta.mkdir(parents=True, exist_ok=True)
    write_tsv(meta / "locus_reference.tsv", matched.values(), list(next(iter(matched.values()))))
    (meta / "targets.json").write_text(json.dumps(dict(loci=loci, targets=targets), indent=2)+"\n")
    traits = read_tsv(args.traits)
    for row in traits:
        basename = Path(row["source_file"]).name.replace(".gwas_munged.all.sumstats.gz", ".hg19.BOLT.txt")
        row["source_file"] = str(args.source_root / basename)
        if not Path(row["source_file"]).is_file():
            raise SystemExit(f"Missing {row['source_file']}")
    write_tsv(meta / "traits_29.tsv", traits, ["task_id", "trait", "source_file"])
    print(f"Prepared {len(loci)} variant-trait loci for 13 variants; {len(matched)} reference variants", flush=True)


def prepare_trait(args):
    meta = args.output_root / "run_metadata"
    source = next(r for r in read_tsv(meta / "traits_29.tsv") if int(r["task_id"]) == args.task_id)
    trait = source["trait"]
    target_data = json.loads((meta / "targets.json").read_text())
    loci = [r for r in target_data["loci"] if r["trait"] == trait]
    locus_ids = {r["locus_id"] for r in loci}
    reference = {}
    for row in read_tsv(meta / "locus_reference.tsv"):
        hits = locus_ids.intersection(row["locus_ids"].split(";"))
        if hits:
            row["hits"] = sorted(hits)
            reference[row["rsid"]] = row
    qc, source_ns = Counter(), Counter()
    observed, duplicates = {}, set()
    summaries = defaultdict(list)
    ma = args.output_root / "input_ma" / f"{trait}.gwas.ma"
    ma.parent.mkdir(parents=True, exist_ok=True)
    temporary = ma.with_suffix(".ma.partial")
    seen = set()
    with Path(source["source_file"]).open() as handle, temporary.open("w") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["SNP", "A1", "A2", "freq", "b", "se", "p", "N"])
        for row in csv.DictReader(handle, delimiter="\t"):
            qc["source_rows"] += 1
            snp = row["SNP"]
            reason = rejection(row)
            locus_reason = rejection(row, allow_palindromic=True)
            if snp in seen:
                reason = "duplicate_id"
                duplicates.add(snp)
            seen.add(snp)
            source_ns[row.get("N", "missing")] += 1
            if snp in target_data["targets"]:
                observed[snp] = dict(trait=trait, rsid=snp, **row, analysis_n=args.analysis_n,
                                     input_qc=reason or "retained", effect_type="marginal_GWAS_beta",
                                     effect_scale="source_trait_scale_unverified")
            if reason:
                qc[reason] += 1
            a1, a2 = row["ALLELE1"].upper(), row["ALLELE0"].upper()
            if not reason:
                writer.writerow([snp, a1, a2, row["A1FREQ"], row["BETA"], row["SE"], row["P_BOLT_LMM"], args.analysis_n])
                qc["retained_ma"] += 1
            if locus_reason or snp in duplicates:
                continue
            ref = reference.get(snp)
            if not ref:
                continue
            sign = frequency_orientation(a1, a2, ref["ld_a1"], ref["ld_a2"],
                                         float(row["A1FREQ"]), float(ref["ld_oriented_eigen_freq"]))
            if int(row["BP"]) != int(ref["hg19_position"]) or int(row["CHR"]) != int(ref["chrom"]):
                qc["locus_coordinate_mismatch"] += 1
                continue
            if sign is None:
                qc["locus_allele_or_frequency_mismatch"] += 1
                continue
            beta, se, freq = float(row["BETA"])*sign, float(row["SE"]), float(row["A1FREQ"])
            for locus_id in ref["hits"]:
                summaries[locus_id].append(dict(rsid=snp, chromosome=ref["chrom"], position=ref["position"],
                    allele1=ref["ld_a1"], allele2=ref["ld_a2"], maf=min(freq,1-freq),
                    beta=beta, se=se, p=row["P_BOLT_LMM"], n=args.analysis_n, z=beta/se,
                    info=row["INFO"], effect_allele_frequency=freq if sign==1 else 1-freq,
                    source_allele1=a1, source_allele0=a2, source_beta=row["BETA"], source_n=row.get("N", ""),
                    source_position_hg19=row["BP"], beta_flipped=int(sign==-1),
                    effect_scale="source_trait_scale_unverified", ld_order=ref["ld_order"]))
    if duplicates:
        raise SystemExit(f"{len(duplicates)} duplicate GWAS IDs; inspect before analysis")
    if qc["retained_ma"] < args.min_ma_rows:
        raise SystemExit(f"Too few retained variants: {qc['retained_ma']}")
    temporary.replace(ma)
    manifest = []
    for locus in loci:
        rows = sorted(summaries[locus["locus_id"]], key=lambda r:int(r["ld_order"]))
        if len(rows) < 50:
            raise SystemExit(f"Too few matched variants in {locus['locus_id']}: {len(rows)}")
        locdir = args.output_root / "loci" / locus["locus_id"]
        write_tsv(locdir / "summary.raw.tsv", rows, list(rows[0]))
        (locdir / "variants.extract").write_text("".join(r["rsid"]+"\n" for r in rows))
        target = observed.get(locus["lead_variant"], {})
        target["locus_input_qc"] = "retained" if any(r["rsid"] == locus["lead_variant"] for r in rows) else "excluded_or_absent"
        p = float(target.get("P_BOLT_LMM", "1"))
        manifest.append({**{k:locus[k] for k in MANIFEST_FIELDS if k in locus},
                         "lead_p":p, "lead_log10p":-math.log10(max(p,1e-300)), "n_variants_raw":len(rows)})
        qc["candidate_loci"] += 1
        qc["candidate_retained_in_locus"] += int(any(r["rsid"] == locus["lead_variant"] for r in rows))
    write_tsv(args.output_root / "trait_manifests" / f"{trait}.tsv", manifest, MANIFEST_FIELDS)
    fields = ["trait", "rsid", "SNP", "CHR", "BP", "ALLELE1", "ALLELE0", "A1FREQ", "BETA", "SE", "P_BOLT_LMM", "GENPOS", "INFO", "N", "R2", "analysis_n", "input_qc", "locus_input_qc", "effect_type", "effect_scale"]
    for snp in target_data["targets"]:
        observed.setdefault(snp, dict(trait=trait,rsid=snp,input_qc="absent_from_GWAS"))
    write_tsv(args.output_root / "candidate_audit" / f"{trait}.tsv", observed.values(), fields)
    qc_path = args.output_root / "qc" / f"{trait}.json"
    qc_path.parent.mkdir(parents=True, exist_ok=True)
    qc_path.write_text(json.dumps(dict(source_file=source["source_file"], counts=dict(qc),
                                     source_n_counts=dict(source_ns), analysis_n=args.analysis_n), indent=2)+"\n")
    print(f"{trait}: {dict(qc)}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["reference", "trait"])
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--panel", type=Path)
    parser.add_argument("--traits", type=Path)
    parser.add_argument("--source-root", type=Path, default=Path("/__vartfbridge__/shared/GWAS_summary_download/ZJX/deMHC"))
    parser.add_argument("--snp-info", type=Path, default=Path("/__vartfbridge__/work/GCTB/hg38_13M_eigen_coordinate_view_20260902/snp.info"))
    parser.add_argument("--hg19-snp-info", type=Path, default=Path("/__vartfbridge__/shared/databases/GCTB/hg19/eigen/snp.info"))
    parser.add_argument("--ld-pattern", default="/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr{chrom}_GEL")
    parser.add_argument("--window-bp", type=int, default=1_500_000)
    parser.add_argument("--task-id", type=int)
    parser.add_argument("--analysis-n", type=int, default=408112)
    parser.add_argument("--min-ma-rows", type=int, default=1_000_000)
    args = parser.parse_args()
    if args.stage == "reference":
        prepare_reference(args)
    else:
        prepare_trait(args)


if __name__ == "__main__":
    main()
