#!/usr/bin/env python3
"""Audit overlap of S1 (210) and S2 (44) K562 variants with equal-coverage (2.30 Mb) DNaseFP and cFOOT controls."""
import csv
import gzip
import json
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "reports/k562_3partition_sldsc_20261224"


def load_bed(path: Path):
    iv = defaultdict(list)
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            c, s, e = line.split("\t")[:3]
            iv[c].append((int(s), int(e)))
    merged, st = {}, {}
    for c, arr in iv.items():
        arr.sort()
        res = []
        cs, ce = arr[0]
        for s, e in arr[1:]:
            if s <= ce:
                ce = max(ce, e)
            else:
                res.append((cs, ce))
                cs, ce = s, e
        res.append((cs, ce))
        merged[c] = res
        st[c] = [x[0] for x in res]
    return merged, st


def overlaps(c: str, s0: int, e0: int, merged, st) -> bool:
    arr = merged.get(c)
    if not arr:
        return False
    idx = bisect_right(st[c], e0 - 1) - 1
    while idx >= 0 and arr[idx][1] > s0:
        a, b = arr[idx]
        if a < e0 and b > s0:
            return True
        idx -= 1
    return False


def main():
    d_m10 = load_bed(ROOT / "reports/k562_dnasefp_matched_foodie_20261223/DNaseFP_matched_FOODIE.FP10.bed3")
    d_def = load_bed(ROOT / "reports/k562_dnasefp_matched_foodie_20261223/ENCFF771QAQ.bed.gz")
    cf_m10 = load_bed(ROOT / "reports/k562_cfoot_matched_foodie_20261223/cFOOT_matched_FOODIE.FP10.bed3")

    s1_path = ROOT / "manuscript/foodie_integrative_analysis_20261123/supplementary_tables/Supplementary_Table_S1_K562_210_candidates.tsv"
    s2_path = ROOT / "manuscript/foodie_integrative_analysis_20261123/supplementary_tables/Supplementary_Table_S2_K562_44_prioritized.tsv"
    s1 = list(csv.DictReader(s1_path.open(), delimiter="\t"))
    s2_keys = {r["variant_key"] for r in csv.DictReader(s2_path.open(), delimiter="\t")}

    out_rows = []
    tier_summary = defaultdict(
        lambda: {
            "n": 0,
            "in_dnase_m10": 0,
            "foodie_only_vs_dnase_m10": 0,
            "in_dnase_m10_anchor1bp": 0,
            "foodie_only_vs_dnase_m10_anchor1bp": 0,
            "fp_overlaps_dnase_m10": 0,
            "fp_foodie_only_vs_dnase_m10": 0,
            "in_dnase_def_raw": 0,
            "in_cfoot_m10": 0,
        }
    )
    for r in s1:
        p = r["variant_hg38"].replace("_", ":").split(":")
        c, pos, alleles = p[0], int(p[1]), p[2]
        assert ">" in alleles, f"Unexpected variant_hg38 allele string: {r['variant_hg38']}"
        ref = alleles.split(">", 1)[0].upper()
        assert ref and set(ref) <= {"A", "C", "G", "T"}, f"Invalid REF allele: {ref}"
        if not c.startswith("chr"):
            c = "chr" + c
        s0, e0 = pos - 1, pos - 1 + len(ref)
        in_dm = overlaps(c, s0, e0, *d_m10)
        in_dm_1bp = overlaps(c, pos - 1, pos, *d_m10)
        fp_s0, fp_e0 = int(r["fp_start0"]), int(r["fp_end0"])
        fp_in_dm = overlaps(c, fp_s0, fp_e0, *d_m10)
        in_dd = overlaps(c, s0, e0, *d_def)
        in_cm = overlaps(c, s0, e0, *cf_m10)
        in_s2 = r["variant_key"] in s2_keys
        tier = r["genetic_priority_tier_v2"]
        out_rows.append({
            "rsid": r["rsid"],
            "variant_key": r["variant_key"],
            "variant_hg38": r["variant_hg38"],
            "trait": r["trait"],
            "fp_id": r["fp_id"],
            "genetic_priority_tier_v2": tier,
            "in_S2_44": int(in_s2),
            "in_DNaseFP_matched_FP10": int(in_dm),
            "partition_vs_DNaseFP_matched_FP10": "Shared_F_D" if in_dm else "FOODIE_only",
            "in_DNaseFP_matched_FP10_anchor1bp": int(in_dm_1bp),
            "fp_overlaps_DNaseFP_matched_FP10": int(fp_in_dm),
            "in_DNaseFP_ENCFF771QAQ_raw": int(in_dd),
            "in_cFOOT_matched_FP10": int(in_cm),
        })
        for grp in (tier, "ALL_S1_210", "ALL_S2_44" if in_s2 else None,
                    "TIER1AB_8" if tier.startswith("Tier1") else None):
            if not grp:
                continue
            d = tier_summary[grp]
            d["n"] += 1
            d["in_dnase_m10"] += int(in_dm)
            d["foodie_only_vs_dnase_m10"] += int(not in_dm)
            d["in_dnase_m10_anchor1bp"] += int(in_dm_1bp)
            d["foodie_only_vs_dnase_m10_anchor1bp"] += int(not in_dm_1bp)
            d["fp_overlaps_dnase_m10"] += int(fp_in_dm)
            d["fp_foodie_only_vs_dnase_m10"] += int(not fp_in_dm)
            d["in_dnase_def_raw"] += int(in_dd)
            d["in_cfoot_m10"] += int(in_cm)

    with (OUT / "s1_s2_variant_partition_overlap.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)

    (OUT / "s1_s2_variant_partition_summary.json").write_text(json.dumps(tier_summary, indent=2) + "\n")
    print(json.dumps(tier_summary, indent=2))


if __name__ == "__main__":
    main()
