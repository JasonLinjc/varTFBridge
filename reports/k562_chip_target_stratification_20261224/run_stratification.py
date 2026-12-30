#!/usr/bin/env python3
"""Stratify ENCODE K562 2026-09-07 ChIP-seq overlap across equal-coverage (2.30 Mb) footprints.

Uses Lambert et al. 2018 (Cell) HumanTFs catalog (Is TF? == Yes) to separate
sequence-specific TFs from cofactors/Pol/RBP/chromatin/repair proteins, and
computes unbiased per-TF base overlap and enrichment across all 310 targets.
"""
import csv
import gzip
import pathlib
import subprocess
from collections import defaultdict

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "reports/k562_chip_target_stratification_20261224"
OUT.mkdir(parents=True, exist_ok=True)

AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
# Compute exact autosomal length from hg38.fa.fai
AUTO_LEN = 0
with open(ROOT / "data/reference/hg38.fa.fai") as f:
    for line in f:
        p = line.split("\t")
        if p[0] in AUTOSOMES:
            AUTO_LEN += int(p[1])

MANIFEST = ROOT / "data/TF_ChIP/ENCODE_K562_TF_ChIP_current_20260907_GRCh38/manifest.tsv"
PEAKS_GZ = ROOT / "data/TF_ChIP/ENCODE_K562_TF_ChIP_current_20260907_GRCh38/K562.ENCODE.TF_ChIP.latest.GRCh38.peaks.bed.gz"
LAMBERT = OUT / "lambert2018_humantfs.csv"

SETS = {
    "FOODIE_FP10": ROOT / "data/K562_fp10_chip_comparison/FOODIE260818EXT1020.K562.FOODIE.FP10.hg38.bed3",
    "DNaseFP_matched_FP10": ROOT / "reports/k562_dnasefp_matched_foodie_20261223/DNaseFP_matched_FOODIE.FP10.bed3",
    "cFOOT_matched_FP10": ROOT / "reports/k562_cfoot_matched_foodie_20261223/cFOOT_matched_FOODIE.FP10.bed3",
}

def load_merged_auto(path):
    iv = defaultdict(list)
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.split("\t")
            c, s, e = p[0], int(p[1]), int(p[2])
            if c in AUTOSOMES and e > s:
                iv[c].append((s, e))
    merged = {}
    total = 0
    for c, arr in iv.items():
        arr.sort()
        res = []
        cs, ce = arr[0]
        for s, e in arr[1:]:
            if s <= ce:
                if e > ce:
                    ce = e
            else:
                res.append((cs, ce))
                total += ce - cs
                cs, ce = s, e
        res.append((cs, ce))
        total += ce - cs
        merged[c] = res
    return merged, total

def write_bed(merged, path):
    with open(path, "w") as out:
        for c in sorted(merged, key=lambda x: int(x[3:])):
            for s, e in merged[c]:
                out.write(f"{c}\t{s}\t{e}\n")

def bedtools_run(args):
    return subprocess.check_output(["bedtools"] + args, text=True)

# 1. Load Lambert 2018 catalog
lambert = {}
with open(LAMBERT, newline="") as f:
    for r in csv.DictReader(f):
        sym = r["HGNC symbol"].strip()
        if sym:
            lambert[sym] = (r["Is TF?"].strip(), r["TF assessment"].strip(), r["DBD"].strip())

# 2. Classify all 310 targets
with open(MANIFEST) as f:
    targets = sorted({r["target"].strip() for r in csv.DictReader(f, delimiter="\t")})

target_meta = {}
aliases = {"C11orf30": "EMSY", "WHSC1": "NSD2", "MLLT1": "MLLT1", "POLR2AphosphoS2": "POLR2A", "POLR2AphosphoS5": "POLR2A"}
cat_counts = defaultdict(int)
for t in targets:
    if t in ("POLR2AphosphoS2", "POLR2AphosphoS5"):
        is_tf, assess, dbd, src = "No", "Phospho-PolII", "PolII", "special_isoform"
    elif t in lambert:
        is_tf, assess, dbd = lambert[t]
        src = "exact"
    elif t in aliases and aliases[t] in lambert:
        is_tf, assess, dbd = lambert[aliases[t]]
        src = f"alias:{aliases[t]}"
    else:
        is_tf, assess, dbd, src = "Unlisted", "Unlisted", "Unknown", "unlisted"
    target_meta[t] = (is_tf, assess, dbd, src)
    cat_counts[is_tf] += 1

print(f"AUTO_LEN={AUTO_LEN:,} bp | targets={len(targets)} | Lambert_classification={dict(cat_counts)}")

# 3. Prepare clean merged autosomal BEDs + disjoint F vs D partitions
tmp = OUT / "_tmp"
tmp.mkdir(exist_ok=True)
set_beds = {}
set_bps = {}
for name, path in SETS.items():
    m, bp = load_merged_auto(path)
    outp = tmp / f"{name}.auto.bed"
    write_bed(m, outp)
    set_beds[name] = outp
    set_bps[name] = bp

for name, cmd in [
    ("FOODIE_only_vs_DNaseFP", ["subtract", "-a", str(set_beds["FOODIE_FP10"]), "-b", str(set_beds["DNaseFP_matched_FP10"])]),
    ("Shared_FOODIE_DNaseFP",  ["intersect", "-a", str(set_beds["FOODIE_FP10"]), "-b", str(set_beds["DNaseFP_matched_FP10"])]),
    ("DNaseFP_only_vs_FOODIE", ["subtract", "-a", str(set_beds["DNaseFP_matched_FP10"]), "-b", str(set_beds["FOODIE_FP10"])]),
]:
    txt = bedtools_run(cmd)
    outp = tmp / f"{name}.auto.bed"
    outp.write_text(txt)
    m, bp = load_merged_auto(outp)
    write_bed(m, outp)
    set_beds[name] = outp
    set_bps[name] = bp

print("Set autosomal bp:", {k: f"{v:,}" for k, v in set_bps.items()})

# 4. Predefine target groups
tf_yes = {t for t in targets if target_meta[t][0] == "Yes"}
tf_known = {t for t in tf_yes if target_meta[t][1] == "Known motif"}
non_tf = {t for t in targets if target_meta[t][0] != "Yes"}
eryth_core = {t for t in ["GATA1", "GATA2", "TAL1", "NFE2", "BACH1", "MAFF", "MAFK"] if t in targets}
ctcf_coh = {t for t in ["CTCF", "RAD21", "SMC3"] if t in targets}
pol_prom = {t for t in ["POLR2A", "TBP", "TAF1", "GTF2F1"] if t in targets}
GROUPS = {
    "All_310_targets": set(targets),
    "Lambert_TF_Yes": tf_yes,
    "Lambert_TF_KnownMotif": tf_known,
    "Non_TF_No_or_Unlisted": non_tf,
    "Erythroid_core_7": eryth_core,
    "CTCF_Cohesin_3": ctcf_coh,
    "Pol2_CorePromoter_4": pol_prom,
}
print("Group sizes:", {k: len(v) for k, v in GROUPS.items()})

# Save target classification table
with open(OUT / "target_classification_310.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["target", "lambert_is_tf", "tf_assessment", "dbd", "match_source", "in_erythroid_core_7", "in_ctcf_cohesin_3", "in_pol2_prom_4"])
    for t in targets:
        w.writerow([t, *target_meta[t], int(t in eryth_core), int(t in ctcf_coh), int(t in pol_prom)])

# 5. Compute merged autosomal genome bp per target and per group
tf_raw = defaultdict(lambda: defaultdict(list))
with gzip.open(PEAKS_GZ, "rt") as f:
    for line in f:
        p = line.split("\t")
        c = p[0]
        if c not in AUTOSOMES:
            continue
        s, e, t = int(p[1]), int(p[2]), p[3]
        if e > s:
            tf_raw[t][c].append((s, e))

def merge_len(by_chr):
    tot = 0
    merged = {}
    for c, arr in by_chr.items():
        arr.sort()
        res = []
        cs, ce = arr[0]
        for s, e in arr[1:]:
            if s <= ce:
                if e > ce:
                    ce = e
            else:
                res.append((cs, ce))
                tot += ce - cs
                cs, ce = s, e
        res.append((cs, ce))
        tot += ce - cs
        merged[c] = res
    return merged, tot

tf_merged = {}
tf_genome_bp = {}
for t in targets:
    m, bp = merge_len(tf_raw[t])
    tf_merged[t] = m
    tf_genome_bp[t] = bp

# Helper: fast merged interval overlap bp against sorted disjoint query intervals
def overlap_bp(a_by_chr, b_by_chr):
    tot = 0
    for c, a_list in a_by_chr.items():
        b_list = b_by_chr.get(c)
        if not b_list:
            continue
        i = j = 0
        na, nb = len(a_list), len(b_list)
        while i < na and j < nb:
            as_, ae = a_list[i]
            bs, be = b_list[j]
            lo = as_ if as_ > bs else bs
            hi = ae if ae < be else be
            if hi > lo:
                tot += hi - lo
            if ae < be:
                i += 1
            else:
                j += 1
    return tot

# Load query sets into memory
set_merged = {}
for name, p in set_beds.items():
    set_merged[name], _ = load_merged_auto(p)

# 6. Group-level overlap & autosomal excess enrichment
group_rows = []
for gname, gset in GROUPS.items():
    # union merged intervals for group
    by_chr = defaultdict(list)
    for t in gset:
        for c, arr in tf_merged[t].items():
            by_chr[c].extend(arr)
    gm, gbp = merge_len(by_chr)
    gfrac = gbp / AUTO_LEN
    row = {"group": gname, "n_targets": len(gset), "genome_union_bp": gbp, "genome_pct": round(100 * gfrac, 3)}
    for sname in set_beds:
        ov = overlap_bp(set_merged[sname], gm)
        pct = ov / set_bps[sname]
        enr = pct / gfrac if gfrac > 0 else 0.0
        row[f"{sname}_pct"] = round(100 * pct, 2)
        row[f"{sname}_enr"] = round(enr, 3)
    group_rows.append(row)

with open(OUT / "category_overlap_summary.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(group_rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(group_rows)

print("\n=== CATEGORY OVERLAP SUMMARY (exact 2.30 Mb equal coverage) ===")
print(f"{'GROUP':24s} {'N':>3s} {'GEN_%':>6s} | {'FOODIE%':>7s} {'F_x':>6s} | {'DNase%':>7s} {'D_x':>6s} | {'cFOOT%':>7s} {'C_x':>6s} | {'Fonly%':>6s} {'Shr%':>6s} {'Donly%':>6s}")
for r in group_rows:
    print(f"{r['group']:24s} {r['n_targets']:3d} {r['genome_pct']:6.2f} | "
          f"{r['FOODIE_FP10_pct']:7.2f} {r['FOODIE_FP10_enr']:6.2f} | "
          f"{r['DNaseFP_matched_FP10_pct']:7.2f} {r['DNaseFP_matched_FP10_enr']:6.2f} | "
          f"{r['cFOOT_matched_FP10_pct']:7.2f} {r['cFOOT_matched_FP10_enr']:6.2f} | "
          f"{r['FOODIE_only_vs_DNaseFP_pct']:6.2f} {r['Shared_FOODIE_DNaseFP_pct']:6.2f} {r['DNaseFP_only_vs_FOODIE_pct']:6.2f}")

# 7. Per-TF base overlap across all 310 targets (unbiased)
tf_rows = []
for t in targets:
    gbp = tf_genome_bp[t]
    gfrac = gbp / AUTO_LEN
    r = {
        "target": t,
        "lambert_is_tf": target_meta[t][0],
        "dbd": target_meta[t][2],
        "genome_bp": gbp,
        "genome_pct": round(100 * gfrac, 4),
    }
    for sname in set_beds:
        ov = overlap_bp(set_merged[sname], tf_merged[t])
        pct = ov / set_bps[sname]
        r[f"{sname}_pct"] = round(100 * pct, 3)
        r[f"{sname}_enr"] = round(pct / gfrac, 2) if gfrac > 0 else 0.0
    r["F_minus_D_pp"] = round(r["FOODIE_FP10_pct"] - r["DNaseFP_matched_FP10_pct"], 2)
    r["F_over_D_ratio"] = round((r["FOODIE_FP10_pct"] + 0.1) / (r["DNaseFP_matched_FP10_pct"] + 0.1), 3)
    r["F_minus_C_pp"] = round(r["FOODIE_FP10_pct"] - r["cFOOT_matched_FP10_pct"], 2)
    tf_rows.append(r)

with open(OUT / "per_tf_overlap_310.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(tf_rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(tf_rows)

# Summarize median across TF categories
print("\n=== PER-TF MEDIAN OVERLAP % ACROSS 310 TARGETS ===")
for label, pred in [
    ("All 310", lambda r: True),
    ("Lambert TF=Yes", lambda r: r["lambert_is_tf"] == "Yes"),
    ("Lambert TF=No/Unlisted", lambda r: r["lambert_is_tf"] != "Yes"),
    ("Erythroid core 7", lambda r: r["target"] in eryth_core),
]:
    sub = [r for r in tf_rows if pred(r)]
    def med(col):
        vals = sorted(x[col] for x in sub)
        n = len(vals)
        return vals[n//2] if n % 2 else 0.5*(vals[n//2-1]+vals[n//2])
    print(f"{label:24s} (n={len(sub):3d}): FOODIE={med('FOODIE_FP10_pct'):5.2f}%  DNaseFP={med('DNaseFP_matched_FP10_pct'):5.2f}%  cFOOT={med('cFOOT_matched_FP10_pct'):5.2f}%")

print("\n=== TOP 15 TARGETS: FOODIE_FP10% - DNaseFP_matched% (largest FOODIE excess) ===")
for r in sorted(tf_rows, key=lambda x: x["F_minus_D_pp"], reverse=True)[:15]:
    print(f"{r['target']:16s} TF={r['lambert_is_tf']:8s} | F={r['FOODIE_FP10_pct']:5.2f}% D={r['DNaseFP_matched_FP10_pct']:5.2f}% C={r['cFOOT_matched_FP10_pct']:5.2f}% | F-D={r['F_minus_D_pp']:+6.2f}pp (F/D={r['F_over_D_ratio']:.2f})")

print("\n=== TOP 15 TARGETS: DNaseFP_matched% - FOODIE_FP10% (largest DNaseFP excess) ===")
for r in sorted(tf_rows, key=lambda x: x["F_minus_D_pp"])[:15]:
    print(f"{r['target']:16s} TF={r['lambert_is_tf']:8s} | F={r['FOODIE_FP10_pct']:5.2f}% D={r['DNaseFP_matched_FP10_pct']:5.2f}% C={r['cFOOT_matched_FP10_pct']:5.2f}% | F-D={r['F_minus_D_pp']:+6.2f}pp (F/D={r['F_over_D_ratio']:.2f})")

print("\n=== ERYTHROID CORE 7 + CTCF/COHESIN/POL2 ===")
for t in ["GATA1","GATA2","TAL1","NFE2","BACH1","MAFF","MAFK","KLF16","SOX6","STAT5A","CTCF","RAD21","SMC3","POLR2A","TBP","TAF1","SP1","NRF1","YY1"]:
    r = next((x for x in tf_rows if x["target"] == t), None)
    if r:
        print(f"{r['target']:10s} TF={r['lambert_is_tf']:3s} gen={r['genome_pct']:4.2f}% | F={r['FOODIE_FP10_pct']:5.2f}% D={r['DNaseFP_matched_FP10_pct']:5.2f}% C={r['cFOOT_matched_FP10_pct']:5.2f}% | F-D={r['F_minus_D_pp']:+6.2f}pp F-C={r['F_minus_C_pp']:+6.2f}pp")

# 8. Multi-factor binding depth: how many unique TFs (Lambert TF=Yes) overlap each footprint midpoint?
print("\n=== DONE -> saved TSVs in", OUT)
