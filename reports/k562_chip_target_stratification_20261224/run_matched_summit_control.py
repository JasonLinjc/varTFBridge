#!/usr/bin/env python3
"""Formal local covariate-matched (chr, length, GC, TSS±1kb) + single-experiment summit±100 bp control.

Directly tests whether FOODIE_FP10 vs. DNaseFP_matched_FP10 per-target ChIP overlap differences
persist after controlling for interval length, GC content, promoter proximity, and peak width.
"""
import csv
import gzip
import json
import math
import mmap
import pathlib
import random
from bisect import bisect_right
from collections import defaultdict

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "reports/k562_chip_target_stratification_20261224"
AUTOSOMES = {f"chr{i}" for i in range(1, 23)}

FOODIE_BED = ROOT / "data/K562_fp10_chip_comparison/FOODIE260818EXT1020.K562.FOODIE.FP10.hg38.bed3"
DNASE_BED = ROOT / "reports/k562_dnasefp_matched_foodie_20261223/DNaseFP_matched_FOODIE.FP10.bed3"
CFOOT_BED = ROOT / "reports/k562_cfoot_matched_foodie_20261223/cFOOT_matched_FOODIE.FP10.bed3"
TSS_BED = ROOT / "data/ABC_FP_results/K562_FOODIE_ATAC/Neighborhoods/GeneList.TSS1kb.bed"
MANIFEST = ROOT / "data/TF_ChIP/ENCODE_K562_TF_ChIP_current_20260907_GRCh38/manifest.tsv"
SEL_DIR = ROOT / "data/TF_ChIP/ENCODE_K562_TF_ChIP_current_20260907_GRCh38/selected_files"
TARGET_CLS = OUT / "target_classification_310.tsv"
HG38_FA = ROOT / "data/reference/hg38.fa"
HG38_FAI = ROOT / "data/reference/hg38.fa.fai"


class FastaReader:
    def __init__(self, fa_path, fai_path):
        self.fh = open(fa_path, "rb")
        self.mm = mmap.mmap(self.fh.fileno(), 0, access=mmap.ACCESS_READ)
        self.idx = {}
        with open(fai_path) as f:
            for line in f:
                p = line.split("\t")
                self.idx[p[0]] = (int(p[1]), int(p[2]), int(p[3]), int(p[4]))

    def gc_frac(self, chrom, start, end):
        length, offset, line_bases, line_bytes = self.idx[chrom]
        s = max(0, start)
        e = min(length, end)
        if e <= s:
            return 0.0
        # compute byte offsets
        def pos_to_off(pos):
            return offset + (pos // line_bases) * line_bytes + (pos % line_bases)
        raw = self.mm[pos_to_off(s):pos_to_off(e)]
        seq = raw.replace(b"\n", b"").upper()
        n = len(seq)
        if n == 0:
            return 0.0
        gc = seq.count(b"G") + seq.count(b"C")
        return gc / n


def load_merged(path):
    iv = defaultdict(list)
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.split("\t")
            c, s, e = p[0], int(p[1]), int(p[2])
            if c in AUTOSOMES and e > s:
                iv[c].append((s, e))
    out = []
    for c in sorted(iv, key=lambda x: int(x[3:])):
        arr = sorted(iv[c])
        cs, ce = arr[0]
        for s, e in arr[1:]:
            if s <= ce:
                if e > ce:
                    ce = e
            else:
                out.append((c, cs, ce))
                cs, ce = s, e
        out.append((c, cs, ce))
    return out


def load_tss_prom():
    prom = defaultdict(list)
    with open(TSS_BED) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.split("\t")
            c, s, e = p[0], int(p[1]), int(p[2])
            if c in AUTOSOMES:
                prom[c].append((s, e))
    merged = {}
    starts = {}
    for c, arr in prom.items():
        arr.sort()
        res = []
        cs, ce = arr[0]
        for s, e in arr[1:]:
            if s <= ce:
                if e > ce:
                    ce = e
            else:
                res.append((cs, ce))
                cs, ce = s, e
        res.append((cs, ce))
        merged[c] = res
        starts[c] = [x[0] for x in res]
    return merged, starts


def in_merged(chrom, pos, merged, starts):
    st = starts.get(chrom)
    if not st:
        return 0
    i = bisect_right(st, pos) - 1
    if i >= 0 and merged[chrom][i][0] <= pos < merged[chrom][i][1]:
        return 1
    return 0


def main():
    rng = random.Random(20261224)
    fa = FastaReader(HG38_FA, HG38_FAI)
    prom, prom_st = load_tss_prom()

    # 1. Load intervals + compute exact midpoint GC, length, TSS±1kb
    def annotate(ivs):
        recs = []
        for c, s, e in ivs:
            mid = (s + e) // 2
            ln = e - s
            gc = fa.gc_frac(c, s, e)
            tss = in_merged(c, mid, prom, prom_st)
            # Bins for exact 1:1 matching: chrom, tss (0/1), len bin (10bp), GC bin (5%)
            lbin = min(15, ln // 10)
            gbin = int(gc * 20)  # 5% bins
            recs.append((c, s, e, mid, ln, gc, tss, (c, tss, lbin, gbin)))
        return recs

    f_raw = annotate(load_merged(FOODIE_BED))
    d_raw = annotate(load_merged(DNASE_BED))
    c_raw = annotate(load_merged(CFOOT_BED))

    def cov_summary(recs, label):
        tot_bp = sum(r[4] for r in recs)
        w_gc = sum(r[4] * r[5] for r in recs) / tot_bp
        w_tss = sum(r[4] * r[6] for r in recs) / tot_bp
        m_len = tot_bp / len(recs)
        return {"set": label, "n_iv": len(recs), "total_bp": tot_bp, "mean_len": round(m_len, 2),
                "weighted_gc_pct": round(100 * w_gc, 2), "weighted_tss1kb_pct": round(100 * w_tss, 2),
                "unweighted_gc_pct": round(100 * sum(r[5] for r in recs) / len(recs), 2),
                "unweighted_tss1kb_pct": round(100 * sum(r[6] for r in recs) / len(recs), 2)}

    cov_rows = [cov_summary(f_raw, "FOODIE_FP10"), cov_summary(d_raw, "DNaseFP_matched_FP10"), cov_summary(c_raw, "cFOOT_matched_FP10")]
    print("=== COVARIATE SUMMARY ===")
    for r in cov_rows:
        print(r)

    # 2. Exact 1:1 matching of FOODIE vs DNaseFP on (chr, TSS±1kb, 10-bp length bin, 5% GC bin)
    f_bins = defaultdict(list)
    d_bins = defaultdict(list)
    for r in f_raw:
        f_bins[r[7]].append(r)
    for r in d_raw:
        d_bins[r[7]].append(r)

    matched_f, matched_d = [], []
    for key in sorted(set(f_bins) & set(d_bins)):
        fl = list(f_bins[key])
        dl = list(d_bins[key])
        rng.shuffle(fl)
        rng.shuffle(dl)
        k = min(len(fl), len(dl))
        matched_f.extend(fl[:k])
        matched_d.extend(dl[:k])

    print(f"\nMatched 1:1 intervals: {len(matched_f):,} pairs (FOODIE retention {100*len(matched_f)/len(f_raw):.1f}%, DNaseFP retention {100*len(matched_d)/len(d_raw):.1f}%)")
    cov_rows.append(cov_summary(matched_f, "FOODIE_matched_1to1"))
    cov_rows.append(cov_summary(matched_d, "DNaseFP_matched_1to1"))
    print("Matched F:", cov_rows[-2])
    print("Matched D:", cov_rows[-1])

    with open(OUT / "covariate_balance_summary.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(cov_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(cov_rows)

    # 3. Pick ONE canonical experiment per target (prefer optimal IDR > conservative IDR > IDR, then largest file size)
    prio = {"optimal IDR thresholded peaks": 0, "conservative IDR thresholded peaks": 1, "IDR thresholded peaks": 2}
    best_exp = {}
    with open(MANIFEST) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            t = r["target"]
            key = (prio.get(r["output_type"], 9), -int(r["file_size"]), r["file_accession"])
            if t not in best_exp or key < best_exp[t][0]:
                best_exp[t] = (key, r["file_accession"], r["experiment"], r["output_type"])

    cls_map = {}
    with open(TARGET_CLS) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            cls_map[r["target"]] = r["lambert_is_tf"]

    # Helper: midpoint hit fraction against summit ± 100 bp intervals (single canonical file per target)
    def load_summit100(acc):
        # find file in SEL_DIR matching accession
        matches = list(SEL_DIR.glob(f"{acc}*.bed.gz"))
        if not matches:
            return None, None
        by_c = defaultdict(list)
        with gzip.open(matches[0], "rt") as f:
            for line in f:
                p = line.split("\t")
                c = p[0]
                if c not in AUTOSOMES:
                    continue
                s, e = int(p[1]), int(p[2])
                # col 10 (idx 9) is summit offset in ENCODE narrowPeak; fallback to midpoint
                if len(p) >= 10 and p[9].strip() not in ("", "-1"):
                    try:
                        summit = s + int(p[9])
                    except ValueError:
                        summit = (s + e) // 2
                else:
                    summit = (s + e) // 2
                by_c[c].append((summit - 100, summit + 100))
        merged, starts = {}, {}
        for c, arr in by_c.items():
            arr.sort()
            res = []
            cs, ce = arr[0]
            for s, e in arr[1:]:
                if s <= ce:
                    if e > ce:
                        ce = e
                else:
                    res.append((cs, ce))
                    cs, ce = s, e
            res.append((cs, ce))
            merged[c] = res
            starts[c] = [x[0] for x in res]
        return merged, starts

    def hit_vec(recs, merged, starts):
        return [in_merged(r[0], r[3], merged, starts) for r in recs]

    # Pre-group matched pairs by chromosome for fast chr-block bootstrap
    def chr_indices(recs):
        d = defaultdict(list)
        for i, r in enumerate(recs):
            d[r[0]].append(i)
        return d

    f_ci = chr_indices(matched_f)
    d_ci = chr_indices(matched_d)
    chroms = sorted(set(f_ci) | set(d_ci))

    # Track unions for key groups on matched intervals
    GROUPS = {
        "Erythroid_core_7": {"GATA1", "GATA2", "TAL1", "NFE2", "BACH1", "MAFF", "MAFK"},
        "CTCF_Cohesin_3": {"CTCF", "RAD21", "SMC3"},
        "Pol2_CorePromoter_4": {"POLR2A", "TBP", "TAF1", "GTF2F1"},
    }
    group_f_any = {g: [0] * len(matched_f) for g in GROUPS}
    group_d_any = {g: [0] * len(matched_d) for g in GROUPS}

    def boot_ci(hf, hd, n_boot=500):
        # chr-block bootstrap CI for (mean(hf) - mean(hd)) * 100 pp
        fc = {c: (sum(hf[i] for i in f_ci[c]), len(f_ci[c])) for c in chroms if c in f_ci}
        dc = {c: (sum(hd[i] for i in d_ci[c]), len(d_ci[c])) for c in chroms if c in d_ci}
        diffs = []
        for _ in range(n_boot):
            sf = nf = sd = nd = 0
            for _j in range(len(chroms)):
                c = chroms[rng.randrange(len(chroms))]
                if c in fc:
                    sf += fc[c][0]; nf += fc[c][1]
                if c in dc:
                    sd += dc[c][0]; nd += dc[c][1]
            diffs.append(100.0 * (sf / nf - sd / nd))
        diffs.sort()
        return diffs[int(0.025 * n_boot)], diffs[int(0.975 * n_boot)]

    rows = []
    for t in sorted(best_exp):
        _, acc, exp, ot = best_exp[t]
        m, st = load_summit100(acc)
        if m is None:
            continue
        hf = hit_vec(matched_f, m, st)
        hd = hit_vec(matched_d, m, st)
        pf = 100.0 * sum(hf) / len(hf)
        pd = 100.0 * sum(hd) / len(hd)
        diff = pf - pd
        lo, hi = boot_ci(hf, hd, n_boot=300) if t in {"CTCF","RAD21","SMC3","GATA1","GATA2","TAL1","NFE2","BACH1","MAFF","MAFK","KLF16","SOX6","E2F1","HCFC1","ZBTB7A","CBFA2T3","CBFA2T2","TCF12","KDM1A","SMARCE1","ARID1B","POLR2A","TBP","TAF1","GTF2F1"} else (float("nan"), float("nan"))
        for g, gset in GROUPS.items():
            if t in gset:
                for i, v in enumerate(hf):
                    if v: group_f_any[g][i] = 1
                for i, v in enumerate(hd):
                    if v: group_d_any[g][i] = 1
        rows.append({
            "target": t, "lambert_is_tf": cls_map.get(t, "Unlisted"),
            "experiment": exp, "file_accession": acc, "output_type": ot,
            "FOODIE_matched_pct": round(pf, 3), "DNaseFP_matched_pct": round(pd, 3),
            "F_minus_D_pp": round(diff, 3),
            "boot95_lo_pp": round(lo, 2) if math.isfinite(lo) else "",
            "boot95_hi_pp": round(hi, 2) if math.isfinite(hi) else "",
        })

    def med(vals):
        v = sorted(vals)
        n = len(v)
        return v[n // 2] if n % 2 else 0.5 * (v[n // 2 - 1] + v[n // 2])

    # Center each target difference relative to the 161 Lambert TF median shift
    yes_rows = [r for r in rows if r["lambert_is_tf"] == "Yes"]
    no_rows = [r for r in rows if r["lambert_is_tf"] == "No"]
    un_rows = [r for r in rows if r["lambert_is_tf"] == "Unlisted"]
    med_all = med([r["F_minus_D_pp"] for r in rows])
    med_yes = med([r["F_minus_D_pp"] for r in yes_rows])
    for r in rows:
        r["F_minus_D_centered_all310_pp"] = round(r["F_minus_D_pp"] - med_all, 3)

    with open(OUT / "matched_summit100_per_target_310.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    # Group summaries with chr-block bootstrap CIs
    grp_rows = []
    for g, gset in GROUPS.items():
        pf = 100.0 * sum(group_f_any[g]) / len(matched_f)
        pd = 100.0 * sum(group_d_any[g]) / len(matched_d)
        lo, hi = boot_ci(group_f_any[g], group_d_any[g], n_boot=500)
        grp_rows.append({
            "group": g, "n_targets": len(gset),
            "FOODIE_matched_pct": round(pf, 2), "DNaseFP_matched_pct": round(pd, 2),
            "F_minus_D_pp": round(pf - pd, 2), "boot95_lo_pp": round(lo, 2), "boot95_hi_pp": round(hi, 2),
        })

    with open(OUT / "matched_summit100_groups.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(grp_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(grp_rows)

    summary = {
        "n_matched_pairs": len(matched_f),
        "n_targets_scored": len(rows),
        "n_lambert_yes": len(yes_rows),
        "n_lambert_no": len(no_rows),
        "n_lambert_unlisted": len(un_rows),
        "median_F_minus_D_all310_pp": round(med_all, 3),
        "median_F_minus_D_lambert_yes_pp": round(med_yes, 3),
        "n_higher_in_FOODIE_all310": sum(1 for r in rows if r["F_minus_D_pp"] > 0),
        "n_higher_in_FOODIE_lambert_yes": sum(1 for r in yes_rows if r["F_minus_D_pp"] > 0),
        "groups": grp_rows,
    }
    (OUT / "matched_summit100_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("\n=== MATCHED (chr, length, GC, TSS±1kb) + SUMMIT±100 SUMMARY ===")
    print(json.dumps(summary, indent=2))
    print("\n=== TOP 8 POSITIVE & NEGATIVE (matched summit±100) ===")
    for r in sorted(rows, key=lambda x: x["F_minus_D_pp"], reverse=True)[:8]:
        print(f"  + {r['target']:12s} ({r['lambert_is_tf']:8s}): F={r['FOODIE_matched_pct']:5.2f}% D={r['DNaseFP_matched_pct']:5.2f}% diff={r['F_minus_D_pp']:+6.2f}pp [{r['boot95_lo_pp']},{r['boot95_hi_pp']}]")
    for r in sorted(rows, key=lambda x: x["F_minus_D_pp"])[:8]:
        print(f"  - {r['target']:12s} ({r['lambert_is_tf']:8s}): F={r['FOODIE_matched_pct']:5.2f}% D={r['DNaseFP_matched_pct']:5.2f}% diff={r['F_minus_D_pp']:+6.2f}pp [{r['boot95_lo_pp']},{r['boot95_hi_pp']}]")


if __name__ == "__main__":
    main()
