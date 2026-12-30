#!/usr/bin/env python3
"""Intersect core FOODIE K562 loci against 6 released GRCh38 ENCODE K562 3D loop sets.

Datasets (all GRCh38, downloaded 2026-12-23 into this directory):
- ENCFF256ZMD.bedpe.gz  : K562 intact Hi-C loops (ENCSR479XDG)
- ENCFF598CLH.bedpe.gz  : K562 intact Hi-C loops (ENCSR479XDG)
- ENCFF757IIX.bedpe.gz  : K562 in situ Hi-C loops (ENCSR545YBD)
- ENCFF693XIL.bedpe.gz  : K562 in situ Hi-C loops (ENCSR545YBD)
- ENCFF511QFN.bedpe.gz  : K562 RNAPII ChIA-PET loops (ENCSR880DSH)
- ENCFF118PBQ.bedpe.gz  : K562 CTCF ChIA-PET loops (ENCSR597AKG)
"""

from __future__ import annotations

import csv
import gzip
from pathlib import Path

ROOT = Path(__file__).resolve().parent

DATASETS = [
    ("intact_HiC_ENCFF256ZMD", "ENCFF256ZMD.bedpe.gz", "hic"),
    ("intact_HiC_ENCFF598CLH", "ENCFF598CLH.bedpe.gz", "hic"),
    ("insitu_HiC_ENCFF757IIX", "ENCFF757IIX.bedpe.gz", "hic"),
    ("insitu_HiC_ENCFF693XIL", "ENCFF693XIL.bedpe.gz", "hic"),
    ("RNAPII_ChIAPET_ENCFF511QFN", "ENCFF511QFN.bedpe.gz", "chiapet"),
    ("CTCF_ChIAPET_ENCFF118PBQ", "ENCFF118PBQ.bedpe.gz", "chiapet"),
]

# Exact GRCh38 footprint intervals + manuscript/MANE TSS coordinates
LOCI = [
    {
        "locus": "NFE2-HS2-HBG2 (Fig1d)",
        "chrom": "chr11",
        "fp_start": 5280748,
        "fp_end": 5280777,
        "targets": {
            "HBG2_TSS_prox": 5254781,
            "HBG1_TSS_prox": 5249859,
            "HBB_TSS": 5229395,
            "HBE1_TSS_prox": 5269945,
        },
    },
    {
        "locus": "rs563995/rs649540-KCNN4 (Fig3c-d)",
        "chrom": "chr19",
        "fp_start": 43774609,
        "fp_end": 43774641,
        "targets": {
            "KCNN4_TSS": 43781262,
            "LYPD5_TSS": 43827206,
            "CADM4_TSS": 43622290,
            "PLAUR_TSS": 43670547,
            "SMG9_TSS": 43728219,
            "ZNF283_TSS": 43831559,
        },
    },
    {
        "locus": "rs187500777-HK1 (Fig4)",
        "chrom": "chr10",
        "fp_start": 69315755,
        "fp_end": 69315776,
        "targets": {
            "HK1_alt_TSS": 69315785,
            "HK1_MANE_TSS": 69318847,
            "HK1_gene_start": 69269984,
            "HKDC1_TSS": 69220292,
            "TACR2_TSS": 69416923,
        },
    },
    {
        "locus": "rs144204502-TK1/AFMID (Fig5a)",
        "chrom": "chr17",
        "fp_start": 78187143,
        "fp_end": 78187159,
        "targets": {
            "TK1_MANE_TSS": 78187052,
            "AFMID_TSS": 78187362,
        },
    },
    {
        "locus": "rs10133795-HOMEZ (Fig5b)",
        "chrom": "chr14",
        "fp_start": 23280398,
        "fp_end": 23280432,
        "targets": {
            "HOMEZ_MANE_TSS": 23286132,
            "RNF212B_TSS": 23237936,
            "SLC7A8_TSS": 23183683,
        },
    },
    {
        "locus": "rs59939420/rs533217053-chr14 (S4)",
        "chrom": "chr14",
        "fp_start": 73741635,
        "fp_end": 73741663,
        "targets": {
            "DNAL1_TSS": 73644875,
            "MIDEAS_ELMSAN1_TSS": 73790285,
            "PNMA1_TSS": 73714384,
        },
    },
]

PAD = 5000  # ±5 kb around footprint and TSS (standard 5-10 kb Hi-C anchor padding)


def overlaps(a1: int, a2: int, b1: int, b2: int, pad: int = 0) -> bool:
    return (a1 - pad) <= b2 and b1 <= (a2 + pad)


def main() -> None:
    wanted_chroms = {loc["chrom"] for loc in LOCI}
    summary_rows = []
    detail_rows = []

    for ds_name, fname, kind in DATASETS:
        fpath = ROOT / fname
        hits_by_key: dict[tuple[str, str], list[dict]] = {}
        anchor_hits_fp: dict[str, int] = {loc["locus"]: 0 for loc in LOCI}
        with gzip.open(fpath, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                c1, x1, x2, c2, y1, y2 = parts[0], int(parts[1]), int(parts[2]), parts[3], int(parts[4]), int(parts[5])
                if c1 != c2 or c1 not in wanted_chroms:
                    continue
                if kind == "hic":
                    score = parts[11] if len(parts) > 11 else ""
                    fdr = parts[17] if len(parts) > 17 else ""
                else:
                    score = parts[6] if len(parts) > 6 else ""
                    fdr = "NA"
                for loc in LOCI:
                    if loc["chrom"] != c1:
                        continue
                    fp1, fp2 = loc["fp_start"], loc["fp_end"]
                    a1_fp = overlaps(x1, x2, fp1, fp2, PAD)
                    a2_fp = overlaps(y1, y2, fp1, fp2, PAD)
                    if not (a1_fp or a2_fp):
                        continue
                    anchor_hits_fp[loc["locus"]] += 1
                    for gname, gtss in loc["targets"].items():
                        # Opposite anchor overlaps target TSS (±PAD)
                        linked = (a1_fp and overlaps(y1, y2, gtss, gtss, PAD)) or (
                            a2_fp and overlaps(x1, x2, gtss, gtss, PAD)
                        )
                        if linked:
                            # Determine exact distance to fp and tss without pad
                            d_fp_1 = max(0, x1 - fp2, fp1 - x2)
                            d_fp_2 = max(0, y1 - fp2, fp1 - y2)
                            d_tss_1 = max(0, x1 - gtss, gtss - x2)
                            d_tss_2 = max(0, y1 - gtss, gtss - y2)
                            if a1_fp and overlaps(y1, y2, gtss, gtss, PAD):
                                exact_pair = (d_fp_1 == 0 and d_tss_2 == 0)
                                d_fp, d_tss = d_fp_1, d_tss_2
                            else:
                                exact_pair = (d_fp_2 == 0 and d_tss_1 == 0)
                                d_fp, d_tss = d_fp_2, d_tss_1
                            rec = {
                                "dataset": ds_name,
                                "locus": loc["locus"],
                                "target": gname,
                                "chrom": c1,
                                "anchor1": f"{x1}-{x2}",
                                "anchor2": f"{y1}-{y2}",
                                "exact_0bp": exact_pair,
                                "dist_fp_bp": d_fp,
                                "dist_tss_bp": d_tss,
                                "score_or_obs": score,
                                "fdr_donut": fdr,
                            }
                            hits_by_key.setdefault((loc["locus"], gname), []).append(rec)
                            detail_rows.append(rec)

        for loc in LOCI:
            for gname in loc["targets"]:
                hs = hits_by_key.get((loc["locus"], gname), [])
                n_exact = sum(h["exact_0bp"] for h in hs)
                best_score = ""
                if hs:
                    try:
                        best = max(hs, key=lambda h: float(h["score_or_obs"]))
                        best_score = f"{best['score_or_obs']}(d_fp={best['dist_fp_bp']},d_tss={best['dist_tss_bp']})"
                    except Exception:
                        best_score = hs[0]["score_or_obs"]
                summary_rows.append({
                    "locus": loc["locus"],
                    "target": gname,
                    "dataset": ds_name,
                    "n_loops_fp_pad5kb": anchor_hits_fp[loc["locus"]],
                    "n_linked_pad5kb": len(hs),
                    "n_linked_exact_0bp": n_exact,
                    "best_loop": best_score,
                })

    with (ROOT / "k562_case_loop_summary.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    if detail_rows:
        with (ROOT / "k562_case_loop_details.tsv").open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(detail_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(detail_rows)

    # Print compact locus × gene matrix
    print("LOCUS | TARGET | exact_0bp_hits (pad5kb_hits) across datasets")
    by_lg: dict[tuple[str, str], list[str]] = {}
    for r in summary_rows:
        if r["n_linked_pad5kb"] > 0:
            short = r["dataset"].replace("intact_HiC_", "iHiC:").replace("insitu_HiC_", "sHiC:").replace("RNAPII_ChIAPET_", "PolII:").replace("CTCF_ChIAPET_", "CTCF:")
            by_lg.setdefault((r["locus"], r["target"]), []).append(
                f"{short}={r['n_linked_exact_0bp']}/{r['n_linked_pad5kb']}[{r['best_loop']}]"
            )
    for loc in LOCI:
        print(f"\n== {loc['locus']} ==")
        for g in loc["targets"]:
            vals = by_lg.get((loc["locus"], g), [])
            print(f"  {g:20s} : " + (" ; ".join(vals) if vals else "NO_LOOP_HIT"))


if __name__ == "__main__":
    main()
