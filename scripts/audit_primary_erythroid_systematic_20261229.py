#!/usr/bin/env python3
"""Systematic overlap audit of K562 FOODIE footprints (FOODIE260818), cell-type
and equal-coverage method controls, and prioritized S1 (210) / S2 (44)
blood-trait variants against verified GRCh38 ENCODE primary human erythroblast
DNase-seq and ChIP-seq peak tracks.

Read-only with respect to frozen manuscript tables; writes derived summary TSVs
to reports/primary_erythroid_bridge_20261229/.

Audit controls implemented (v2):
- Strict GRCh38 autosomes (chr1-chr22) for primary rates and statistics
- Coordinate sensitivity: full interval, 1-bp midpoint, fixed 25-bp window, and
  variant REF-span / 1-bp anchor
- Empirical null fold enrichment via 100x bedtools shuffle (-chrom -excl hg38 N-gaps)
- Promoter (GENCODE v41 protein-coding TSS +/-2 kb) vs distal stratification +
  Cochran-Mantel-Haenszel (CMH) stratified OR & two-sided P
- Mutually exclusive backgrounds (excluding S2/S1 footprints from background)
- Unique-footprint deduplication for S2 (42), S2 Tier 1A/1B (7 / 4), and merged
  non-overlapping genomic locus deduplication (41 regions)
- Corrected REF-span variant partition (25/44 FOODIE_only, 129/210 S1) plus
  full-footprint overlap partition sensitivity (20 FOODIE_only vs 22 Shared)
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import pathlib
import re
import subprocess
import tempfile
from collections import Counter, defaultdict

import numpy as np
from scipy.stats import chi2, fisher_exact

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "reports/primary_erythroid_bridge_20261229"
PEAK_DIR = pathlib.Path("/tmp/primary_erythroid_sys")
TSS_BED = ROOT / "ABC-FP/reference/hg38/gencode.v41.protGeneTranscripts.hg38.TSS500bp.bed"
HG38_FA = ROOT / "data/reference/hg38.fa"
HG38_FAI = ROOT / "data/reference/hg38.fa.fai"
N_SHUFFLES = 100

AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
AUTOSOME_ORDER = [f"chr{i}" for i in range(1, 23)]

PRIMARY_TRACKS = [
    {
        "id": "fetal_dnase_1",
        "accession": "ENCSR059YWJ",
        "file_acc": "ENCFF253NOJ",
        "donor": "ENCDO621CMS",
        "assay": "DNase-seq",
        "biosample": "Fetal erythroblast (donor ENCDO621CMS, dataset 1)",
        "format": "hotspot3_bed3plus",
        "path": PEAK_DIR / "ENCFF253NOJ.bed.gz",
    },
    {
        "id": "fetal_dnase_2",
        "accession": "ENCSR514POY",
        "file_acc": "ENCFF404PZM",
        "donor": "ENCDO621CMS",
        "assay": "DNase-seq",
        "biosample": "Fetal erythroblast (donor ENCDO621CMS, dataset 2)",
        "format": "hotspot3_bed3plus",
        "path": PEAK_DIR / "ENCFF404PZM.bed.gz",
    },
    {
        "id": "epo20d_hspc_dnase",
        "accession": "ENCSR115YPI",
        "file_acc": "ENCFF515CNP",
        "donor": "ENCDO937OUY",
        "assay": "DNase-seq",
        "biosample": "EPO-20d differentiated CD34+ HSPC (donor ENCDO937OUY; NOT undifferentiated CD34+)",
        "format": "narrowPeak",
        "path": PEAK_DIR / "ENCFF515CNP.bed.gz",
    },
    {
        "id": "pb_male_gata1",
        "accession": "ENCSR000EXP",
        "file_acc": "ENCFF115XBG",
        "donor": "ENCDO272AAA",
        "assay": "GATA1 ChIP-seq",
        "biosample": "PB-derived male erythroblast (conservative IDR; donor ENCDO272AAA)",
        "format": "narrowPeak",
        "path": PEAK_DIR / "ENCFF115XBG.bed.gz",
    },
    {
        "id": "fetal_gata1",
        "accession": "ENCSR000EXR",
        "file_acc": "ENCFF176LMS",
        "donor": "ENCDO273AAA",
        "assay": "GATA1 ChIP-seq",
        "biosample": "Fetal 16-19wk erythroblast (conservative IDR; donor ENCDO273AAA; shallow 2,073 peaks)",
        "format": "narrowPeak",
        "path": PEAK_DIR / "ENCFF176LMS.bed.gz",
    },
    {
        "id": "pb_male_polr2a",
        "accession": "ENCSR000EXO",
        "file_acc": "ENCFF405USG",
        "donor": "ENCDO272AAA",
        "assay": "POLR2A ChIP-seq",
        "biosample": "PB-derived male erythroblast (conservative IDR; donor ENCDO272AAA)",
        "format": "narrowPeak",
        "path": PEAK_DIR / "ENCFF405USG.bed.gz",
    },
]


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_hg38_auto_genome_and_gaps() -> tuple[pathlib.Path, pathlib.Path, int, int]:
    """Build (cached in PEAK_DIR) GRCh38 autosome .genome and N-gap BED (>=100 bp N runs)."""
    genome_p = PEAK_DIR / "hg38_autosomes.genome"
    gaps_p = PEAK_DIR / "hg38_autosomes_ngaps.bed"
    meta_p = PEAK_DIR / "hg38_autosomes_meta.json"
    if genome_p.exists() and gaps_p.exists() and meta_p.exists():
        meta = json.loads(meta_p.read_text())
        return genome_p, gaps_p, meta["total_auto_bp"], meta["non_n_auto_bp"]

    sizes = {}
    for line in HG38_FAI.read_text().splitlines():
        parts = line.split("\t")
        if parts[0] in AUTOSOMES:
            sizes[parts[0]] = int(parts[1])
    with open(genome_p, "w") as fh:
        for c in AUTOSOME_ORDER:
            fh.write(f"{c}\t{sizes[c]}\n")

    total_auto_bp = sum(sizes.values())
    n_bp_total = 0
    gap_rows = []
    # Stream hg38.fa once for autosome N-runs
    cur_chr = None
    pos = 0
    in_n = False
    n_start = 0
    with open(HG38_FA, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur_chr in AUTOSOMES and in_n:
                    if pos - n_start >= 100:
                        gap_rows.append((cur_chr, n_start, pos))
                    n_bp_total += pos - n_start
                cur_chr = line[1:].split()[0]
                pos = 0
                in_n = False
                continue
            if cur_chr not in AUTOSOMES:
                continue
            s = line.strip().upper()
            if "N" not in s and not in_n:
                pos += len(s)
                continue
            for ch in s:
                if ch == "N":
                    if not in_n:
                        in_n = True
                        n_start = pos
                else:
                    if in_n:
                        if pos - n_start >= 100:
                            gap_rows.append((cur_chr, n_start, pos))
                        n_bp_total += pos - n_start
                        in_n = False
                pos += 1
        if cur_chr in AUTOSOMES and in_n:
            if pos - n_start >= 100:
                gap_rows.append((cur_chr, n_start, pos))
            n_bp_total += pos - n_start

    with open(gaps_p, "w") as fh:
        for c, s0, e0 in gap_rows:
            fh.write(f"{c}\t{s0}\t{e0}\n")

    non_n_auto_bp = total_auto_bp - n_bp_total
    meta_p.write_text(
        json.dumps(
            {
                "total_auto_bp": total_auto_bp,
                "n_bp_total": n_bp_total,
                "non_n_auto_bp": non_n_auto_bp,
                "n_gap_blocks_ge100bp": len(gap_rows),
            },
            indent=2,
        )
        + "\n"
    )
    return genome_p, gaps_p, total_auto_bp, non_n_auto_bp


def load_bed_intervals(path: pathlib.Path, has_header: bool = False, autosomes_only: bool = True) -> list[tuple[str, int, int]]:
    opener = gzip.open if path.suffix == ".gz" else open
    out = []
    with opener(path, "rt") as fh:
        for idx, line in enumerate(fh):
            if not line.strip() or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue
            if has_header and idx == 0:
                continue
            parts = line.rstrip("\n").split("\t")
            chrom = parts[0]
            if chrom in ("Chrom", "chrom", "chr"):
                continue
            if autosomes_only and chrom not in AUTOSOMES:
                continue
            s, e = int(parts[1]), int(parts[2])
            if e > s:
                out.append((chrom, s, e))
    return out


def merge_intervals(intervals: list[tuple[str, int, int]]) -> list[tuple[str, int, int]]:
    if not intervals:
        return []
    by_chr: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for c, s, e in intervals:
        by_chr[c].append((s, e))
    merged = []
    for c in sorted(by_chr):
        segs = sorted(by_chr[c])
        cs, ce = segs[0]
        for s, e in segs[1:]:
            if s <= ce:
                if e > ce:
                    ce = e
            else:
                merged.append((c, cs, ce))
                cs, ce = s, e
        merged.append((c, cs, ce))
    return merged


def write_bed4(intervals: list[tuple[str, int, int]], path: pathlib.Path) -> None:
    with open(path, "w") as fh:
        for i, (c, s, e) in enumerate(intervals):
            fh.write(f"{c}\t{s}\t{e}\t{i}\n")


def to_midpoints(intervals: list[tuple[str, int, int]]) -> list[tuple[str, int, int]]:
    return [(c, (s + e) // 2, (s + e) // 2 + 1) for c, s, e in intervals]


def to_fixed_25bp(intervals: list[tuple[str, int, int]]) -> list[tuple[str, int, int]]:
    out = []
    for c, s, e in intervals:
        mid = (s + e) // 2
        out.append((c, max(0, mid - 12), mid + 13))
    return out


def bedtools_overlap_indices(query_bed: pathlib.Path, target_bed: pathlib.Path) -> set[int]:
    cmd = ["bedtools", "intersect", "-u", "-a", str(query_bed), "-b", str(target_bed)]
    res = subprocess.run(cmd, check=True, capture_output=True, text=True)
    return {int(line.split("\t")[3]) for line in res.stdout.splitlines() if line}


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    denom = 1 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / denom
    return (max(0.0, center - half), min(1.0, center + half))


def cmh_2x2xK(tables: list[tuple[int, int, int, int]]) -> tuple[float, float]:
    """Cochran-Mantel-Haenszel pooled OR and two-sided chi-square P across K 2x2 tables (a,b,c,d)."""
    num_or = 0.0
    den_or = 0.0
    num_chi = 0.0
    var_chi = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n == 0:
            continue
        num_or += (a * d) / n
        den_or += (b * c) / n
        r1 = a + b
        r2 = c + d
        c1 = a + c
        c2 = b + d
        num_chi += a - (r1 * c1) / n
        if n > 1:
            var_chi += (r1 * r2 * c1 * c2) / (n * n * (n - 1))
    or_mh = num_or / den_or if den_or > 0 else float("inf")
    if var_chi <= 0:
        return or_mh, float("nan")
    stat = (abs(num_chi) - 0.5) ** 2 / var_chi if abs(num_chi) > 0.5 else 0.0
    pval = float(chi2.sf(stat, df=1))
    return or_mh, pval


def load_promoter_intervals(window: int = 2000) -> list[tuple[str, int, int]]:
    """GENCODE v41 protein-coding TSS (col 5) +/- window bp, autosomes merged."""
    segs = []
    with open(TSS_BED) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            chrom = parts[0]
            if chrom not in AUTOSOMES:
                continue
            tss = int(parts[4])
            segs.append((chrom, max(0, tss - window), tss + window))
    return merge_intervals(segs)


def inspect_track_qc(tr: dict) -> dict:
    """Compute width quantiles, q-value cap stats, and HOMEZ summit_density percentile."""
    widths = []
    qvals = []
    summit_dens = []
    with gzip.open(tr["path"], "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if parts[0] not in AUTOSOMES:
                continue
            widths.append(int(parts[2]) - int(parts[1]))
            if tr["format"] == "narrowPeak" and len(parts) >= 9:
                qvals.append(float(parts[8]))
            elif tr["format"] == "hotspot3_bed3plus" and len(parts) >= 6:
                summit_dens.append(float(parts[5]))
    q25, med, q75 = np.percentile(widths, [25, 50, 75])
    info = {
        "width_min_bp": int(min(widths)),
        "width_q25_bp": round(float(q25), 1),
        "width_median_bp": round(float(med), 1),
        "width_q75_bp": round(float(q75), 1),
        "width_max_bp": int(max(widths)),
        "qval_cap_summary": "NA (Hotspot3 has no q-value column)",
        "homez_density_pct": "",
    }
    if qvals:
        cnt = Counter(round(q, 5) for q in qvals)
        top_q, top_n = cnt.most_common(1)[0]
        neg_n = sum(1 for q in qvals if q < 0)
        info["qval_cap_summary"] = f"mode={top_q} ({100.0*top_n/len(qvals):.1f}% of peaks); neg_q_count={neg_n}"
    if summit_dens:
        arr = np.array(summit_dens)
        ref_val = 0.2769536 if tr["id"] == "fetal_dnase_1" else 0.9470302
        pct = 100.0 * float(np.mean(arr <= ref_val))
        info["homez_density_pct"] = f"{pct:.2f}% (value={ref_val:.4f}, median={float(np.median(arr)):.3f})"
    return info


def run_empirical_shuffle(
    query_bed: pathlib.Path,
    n_query: int,
    target_beds: dict[str, pathlib.Path],
    genome_p: pathlib.Path,
    gaps_p: pathlib.Path,
    obs_counts: dict[str, int],
    n_shuffles: int = N_SHUFFLES,
) -> list[dict]:
    """Run n_shuffles chromosome-preserving, gap-excluding bedtools shuffle iterations."""
    null_hits: dict[str, list[float]] = {tid: [] for tid in target_beds}
    with tempfile.TemporaryDirectory(prefix="shuf_") as sd:
        sdp = pathlib.Path(sd)
        for seed in range(1, n_shuffles + 1):
            shuf_bed = sdp / f"s_{seed}.bed"
            cmd = [
                "bedtools",
                "shuffle",
                "-i",
                str(query_bed),
                "-g",
                str(genome_p),
                "-excl",
                str(gaps_p),
                "-chrom",
                "-noOverlapping",
                "-seed",
                str(seed),
            ]
            # Note: -noOverlapping can occasionally fail on very dense chromosomes; fallback without it if needed
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode != 0:
                cmd.remove("-noOverlapping")
                res = subprocess.run(cmd, check=True, capture_output=True, text=True)
            shuf_bed.write_text(res.stdout)
            for tid, tbed in target_beds.items():
                k = len(bedtools_overlap_indices(shuf_bed, tbed))
                null_hits[tid].append(k / n_query)

    rows = []
    for tid, vals in null_hits.items():
        arr = np.array(vals)
        obs_rate = obs_counts[tid] / n_query
        mean_null = float(np.mean(arr))
        sd_null = float(np.std(arr, ddof=1))
        fold = obs_rate / mean_null if mean_null > 0 else float("inf")
        emp_p = (int(np.sum(arr >= obs_rate)) + 1) / (n_shuffles + 1)
        rows.append(
            {
                "query_set": "K562_FOODIE_raw_autosomes_59713",
                "target_track": tid,
                "n_query": n_query,
                "n_shuffles": n_shuffles,
                "obs_overlap_n": obs_counts[tid],
                "obs_overlap_pct": round(100.0 * obs_rate, 3),
                "null_mean_pct": round(100.0 * mean_null, 4),
                "null_sd_pct": round(100.0 * sd_null, 4),
                "empirical_fold_enrichment": round(fold, 2),
                "empirical_p_one_sided": f"{emp_p:.4g}",
            }
        )
    return rows


def main() -> None:
    genome_p, gaps_p, total_auto_bp, non_n_auto_bp = ensure_hg38_auto_genome_and_gaps()
    print(f"GRCh38 autosomes: total={total_auto_bp:,} bp | non-N={non_n_auto_bp:,} bp")

    with tempfile.TemporaryDirectory(prefix="primary_ery_sys_v2_") as tmpd_str:
        tmpd = pathlib.Path(tmpd_str)

        # 0. Promoter +/-2 kb BED
        prom_segs = load_promoter_intervals(window=2000)
        prom_bed = tmpd / "gencode_v41_tss_pm2kb.bed"
        write_bed4(prom_segs, prom_bed)
        print(f"GENCODE v41 protein-coding TSS +/-2kb merged intervals: {len(prom_segs):,} ({sum(e-s for _,s,e in prom_segs)/1e6:.2f} Mb)")

        # 1. Load & summarize primary tracks (STRICT AUTOSOMES ONLY)
        track_intervals_auto: dict[str, list[tuple[str, int, int]]] = {}
        track_beds: dict[str, pathlib.Path] = {}
        track_meta_rows = []

        for tr in PRIMARY_TRACKS:
            raw_auto = load_bed_intervals(tr["path"], has_header=False, autosomes_only=True)
            merged_auto = merge_intervals(raw_auto)
            bp_auto = sum(e - s for _, s, e in merged_auto)
            p_bed = tmpd / f"target_{tr['id']}.bed"
            write_bed4(merged_auto, p_bed)
            track_intervals_auto[tr["id"]] = merged_auto
            track_beds[tr["id"]] = p_bed
            qc = inspect_track_qc(tr)
            track_meta_rows.append(
                {
                    "track_id": tr["id"],
                    "accession": tr["accession"],
                    "file_acc": tr["file_acc"],
                    "donor": tr["donor"],
                    "assay": tr["assay"],
                    "format": tr["format"],
                    "biosample": tr["biosample"],
                    "n_raw_peaks_auto": len(raw_auto),
                    "n_merged_peaks_auto": len(merged_auto),
                    "width_min_bp": qc["width_min_bp"],
                    "width_q25_bp": qc["width_q25_bp"],
                    "width_median_bp": qc["width_median_bp"],
                    "width_q75_bp": qc["width_q75_bp"],
                    "width_max_bp": qc["width_max_bp"],
                    "autosome_merged_bp": bp_auto,
                    "non_n_autosome_pct": round(100.0 * bp_auto / non_n_auto_bp, 4),
                    "qval_cap_summary": qc["qval_cap_summary"],
                    "homez_density_pct": qc["homez_density_pct"],
                    "file_sha256": sha256_file(tr["path"]),
                }
            )

        composites = {
            "fetal_dnase_union": (
                merge_intervals(track_intervals_auto["fetal_dnase_1"] + track_intervals_auto["fetal_dnase_2"]),
                "ENCDO621CMS (single fetal donor, 2 datasets)",
                "Union of ENCSR059YWJ + ENCSR514POY (same fetal donor ENCDO621CMS)",
            ),
            "any_primary_dnase": (
                merge_intervals(
                    track_intervals_auto["fetal_dnase_1"]
                    + track_intervals_auto["fetal_dnase_2"]
                    + track_intervals_auto["epo20d_hspc_dnase"]
                ),
                "ENCDO621CMS + ENCDO937OUY (fetal erythroblast + EPO-20d HSPC)",
                "Union of fetal erythroblast DNase (ENCDO621CMS) + EPO-20d differentiated HSPC DNase (ENCDO937OUY)",
            ),
            "any_primary_gata1": (
                merge_intervals(track_intervals_auto["pb_male_gata1"] + track_intervals_auto["fetal_gata1"]),
                "ENCDO272AAA (99.3% of bp) + ENCDO273AAA (0.7% unique)",
                "Union of PB male erythroblast GATA1 (ENCSR000EXP, dominant) + fetal erythroblast GATA1 (ENCSR000EXR, shallow)",
            ),
        }
        for cid, (segs, donor_str, bio_str) in composites.items():
            p_bed = tmpd / f"target_{cid}.bed"
            write_bed4(segs, p_bed)
            track_beds[cid] = p_bed
            bp_auto = sum(e - s for _, s, e in segs)
            ws = [e - s for _, s, e in segs]
            q25, med, q75 = np.percentile(ws, [25, 50, 75])
            track_meta_rows.append(
                {
                    "track_id": cid,
                    "accession": "COMPOSITE",
                    "file_acc": "COMPOSITE",
                    "donor": donor_str,
                    "assay": "DNase-seq" if "dnase" in cid else "GATA1 ChIP-seq",
                    "format": "merged_bed3",
                    "biosample": bio_str,
                    "n_raw_peaks_auto": "",
                    "n_merged_peaks_auto": len(segs),
                    "width_min_bp": int(min(ws)),
                    "width_q25_bp": round(float(q25), 1),
                    "width_median_bp": round(float(med), 1),
                    "width_q75_bp": round(float(q75), 1),
                    "width_max_bp": int(max(ws)),
                    "autosome_merged_bp": bp_auto,
                    "non_n_autosome_pct": round(100.0 * bp_auto / non_n_auto_bp, 4),
                    "qval_cap_summary": "Composite union",
                    "homez_density_pct": "",
                    "file_sha256": "",
                }
            )

        target_ids = [
            "fetal_dnase_1",
            "fetal_dnase_2",
            "fetal_dnase_union",
            "epo20d_hspc_dnase",
            "any_primary_dnase",
            "pb_male_gata1",
            "fetal_gata1",
            "any_primary_gata1",
            "pb_male_polr2a",
        ]
        track_auto_frac = {r["track_id"]: r["autosome_merged_bp"] / non_n_auto_bp for r in track_meta_rows}

        # 2. Load footprint sets (STRICT AUTOSOMES ONLY)
        fp_defs = [
            ("K562_FOODIE_raw", ROOT / "data/FOODIE_latest_260818/PanCell21_NDR_FP/footprints/K562_NDR_Called_Footprints.bed", True),
            ("GM12878_FOODIE_raw", ROOT / "data/FOODIE_latest_260818/PanCell21_NDR_FP/footprints/GM12878_NDR_Called_Footprints.bed", True),
            ("HepG2_FOODIE_raw", ROOT / "data/FOODIE_latest_260818/PanCell21_NDR_FP/footprints/HepG2_NDR_Called_Footprints.bed", True),
            ("K562_FOODIE_FP10", ROOT / "data/K562_fp10_chip_comparison/FOODIE260818EXT1020.K562.FOODIE.FP10.hg38.bed3", False),
            ("K562_DNaseFP_matched_FP10", ROOT / "reports/k562_dnasefp_matched_foodie_20261223/DNaseFP_matched_FOODIE.FP10.bed3", False),
            ("K562_cFOOT_matched_FP10", ROOT / "reports/k562_cfoot_matched_foodie_20261223/cFOOT_matched_FOODIE.FP10.bed3", False),
            ("K562_3part_Shared_F_D", ROOT / "reports/k562_3partition_sldsc_20261224/Shared_F_D.bed3", False),
            ("K562_3part_FOODIE_only", ROOT / "reports/k562_3partition_sldsc_20261224/FOODIE_only.bed3", False),
            ("K562_3part_DNaseFP_only", ROOT / "reports/k562_3partition_sldsc_20261224/DNaseFP_only.bed3", False),
        ]

        fp_dict: dict[str, list[tuple[str, int, int]]] = {}
        for label, path, hdr in fp_defs:
            fp_dict[label] = load_bed_intervals(path, has_header=hdr, autosomes_only=True)

        # Split K562_FOODIE_raw (autosomes) vs DNaseFP_matched_FP10
        dnase_m_bed = tmpd / "dnase_matched_auto.bed"
        write_bed4(fp_dict["K562_DNaseFP_matched_FP10"], dnase_m_bed)
        k562_auto_bed = tmpd / "k562_raw_auto.bed"
        write_bed4(fp_dict["K562_FOODIE_raw"], k562_auto_bed)
        raw_shared_idx = bedtools_overlap_indices(k562_auto_bed, dnase_m_bed)
        fp_dict["K562_FOODIE_raw_Shared_vs_DNaseMatched"] = [fp_dict["K562_FOODIE_raw"][i] for i in range(len(fp_dict["K562_FOODIE_raw"])) if i in raw_shared_idx]
        fp_dict["K562_FOODIE_raw_FOODIE_only_vs_DNaseMatched"] = [fp_dict["K562_FOODIE_raw"][i] for i in range(len(fp_dict["K562_FOODIE_raw"])) if i not in raw_shared_idx]

        # 3. Load S1 (210) & S2 (44) with CORRECTED REF-span partition + full-footprint partition
        part_map = {}
        with open(ROOT / "reports/k562_3partition_sldsc_20261224/s1_s2_variant_partition_overlap.tsv") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                part_map[(row["variant_key"], row["trait"], row["fp_id"])] = row

        s1_rows = []
        with open(ROOT / "manuscript/foodie_integrative_analysis_20261123/supplementary_tables/Supplementary_Table_S1_K562_210_candidates.tsv") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                key = (row["variant_key"], row["trait"], row["fp_id"])
                pinfo = part_map[key]
                chrom = "chr" + row["variant_key"].split(":")[0]
                assert chrom in AUTOSOMES, f"Non-autosome S1 variant: {chrom}"
                pos1 = int(row["variant_key"].split(":")[1])
                ref = row["variant_hg38"].split(":")[2].split(">")[0].upper()
                # Parse locus_id window for regional deduplication
                m_loc = re.search(r"chr\d+_(\d+)_(\d+)", row["locus_id"])
                loc_s, loc_e = (int(m_loc.group(1)), int(m_loc.group(2))) if m_loc else (pos1 - 500000, pos1 + 500000)
                s1_rows.append(
                    {
                        "rsid": row["rsid"],
                        "variant_key": row["variant_key"],
                        "trait": row["trait"],
                        "locus_id": row["locus_id"],
                        "loc_s": loc_s,
                        "loc_e": loc_e,
                        "fp_id": row["fp_id"],
                        "tier": row["genetic_priority_tier_v2"],
                        "in_S2": pinfo["in_S2_44"] == "1",
                        "partition_ref": pinfo["partition_vs_DNaseFP_matched_FP10"],
                        "in_dnase_anchor1bp": pinfo["in_DNaseFP_matched_FP10_anchor1bp"] == "1",
                        "fp_overlaps_dnase": pinfo["fp_overlaps_DNaseFP_matched_FP10"] == "1",
                        "chrom": chrom,
                        "pos0": pos1 - 1,
                        "pos1": pos1,
                        "ref_end0": pos1 - 1 + len(ref),
                        "fp_start0": int(row["fp_start0"]),
                        "fp_end0": int(row["fp_end0"]),
                    }
                )
        assert len(s1_rows) == 210
        s2_rows = [r for r in s1_rows if r["in_S2"]]
        assert len(s2_rows) == 44
        assert sum(1 for r in s2_rows if r["partition_ref"] == "FOODIE_only") == 25
        assert sum(1 for r in s2_rows if r["partition_ref"] == "Shared_F_D") == 19

        # Exclude S1 / S2 footprints from K562_FOODIE_raw for MUTUALLY EXCLUSIVE background tests
        s2_fp_coords = {(r["chrom"], r["fp_start0"], r["fp_end0"]) for r in s2_rows}
        s1_fp_coords = {(r["chrom"], r["fp_start0"], r["fp_end0"]) for r in s1_rows}
        fp_dict["K562_FOODIE_raw_excl_S2"] = [x for x in fp_dict["K562_FOODIE_raw"] if x not in s2_fp_coords]
        fp_dict["K562_FOODIE_raw_excl_S1"] = [x for x in fp_dict["K562_FOODIE_raw"] if x not in s1_fp_coords]
        fp_dict["K562_FOODIE_raw_FOODIE_only_excl_S2"] = [x for x in fp_dict["K562_FOODIE_raw_FOODIE_only_vs_DNaseMatched"] if x not in s2_fp_coords]
        print(
            f"Mutually exclusive K562 autosome backgrounds: all={len(fp_dict['K562_FOODIE_raw'])}, "
            f"excl_S2={len(fp_dict['K562_FOODIE_raw_excl_S2'])}, excl_S1={len(fp_dict['K562_FOODIE_raw_excl_S1'])}"
        )

        # 4. Evaluate genome-wide sets across interval, midpoint_1bp, fixed_25bp AND promoter/distal strata
        summary_rows = []
        strata_rows = []
        gw_hits_cache: dict[tuple[str, str], dict[str, set[int]]] = {}
        gw_prom_cache: dict[tuple[str, str], set[int]] = {}
        gw_n_cache: dict[str, int] = {}

        gw_order = [
            "K562_FOODIE_raw",
            "K562_FOODIE_raw_excl_S2",
            "K562_FOODIE_raw_excl_S1",
            "K562_FOODIE_raw_Shared_vs_DNaseMatched",
            "K562_FOODIE_raw_FOODIE_only_vs_DNaseMatched",
            "K562_FOODIE_raw_FOODIE_only_excl_S2",
            "GM12878_FOODIE_raw",
            "HepG2_FOODIE_raw",
            "K562_FOODIE_FP10",
            "K562_DNaseFP_matched_FP10",
            "K562_cFOOT_matched_FP10",
            "K562_3part_Shared_F_D",
            "K562_3part_FOODIE_only",
            "K562_3part_DNaseFP_only",
        ]

        for label in gw_order:
            segs = fp_dict[label]
            n = len(segs)
            gw_n_cache[label] = n
            units_to_run = [("footprint_interval", segs), ("midpoint_1bp", to_midpoints(segs))]
            if label in ("K562_FOODIE_raw", "K562_FOODIE_raw_excl_S2", "K562_FOODIE_raw_FOODIE_only_excl_S2", "GM12878_FOODIE_raw", "HepG2_FOODIE_raw", "K562_FOODIE_FP10", "K562_DNaseFP_matched_FP10", "K562_cFOOT_matched_FP10", "K562_3part_FOODIE_only", "K562_3part_DNaseFP_only"):
                units_to_run.append(("fixed_25bp", to_fixed_25bp(segs)))
            for unit_name, u_segs in units_to_run:
                q_bed = tmpd / f"q_{label}_{unit_name}.bed"
                write_bed4(u_segs, q_bed)
                med_w = float(np.median([e - s for _, s, e in u_segs]))
                prom_idx = bedtools_overlap_indices(q_bed, prom_bed)
                gw_prom_cache[(label, unit_name)] = prom_idx
                hits = {tid: bedtools_overlap_indices(q_bed, track_beds[tid]) for tid in target_ids}
                hits["fetal_dnase_both"] = hits["fetal_dnase_1"] & hits["fetal_dnase_2"]
                gw_hits_cache[(label, unit_name)] = hits
                for tid in target_ids + ["fetal_dnase_both"]:
                    k = len(hits[tid])
                    lo, hi = wilson_ci(k, n)
                    base_frac = track_auto_frac.get(tid, float("nan"))
                    naive_ratio = (k / n) / base_frac if (n > 0 and not math.isnan(base_frac) and base_frac > 0) else float("nan")
                    summary_rows.append(
                        {
                            "group_type": "genome_wide_autosomes",
                            "group_id": label,
                            "unit": unit_name,
                            "n_total": n,
                            "median_query_width_bp": med_w,
                            "promoter_pct": round(100.0 * len(prom_idx) / n, 2),
                            "target_track": tid,
                            "n_overlap": k,
                            "pct_overlap": round(100.0 * k / n, 2),
                            "ci95_low_pct": round(100.0 * lo, 2),
                            "ci95_high_pct": round(100.0 * hi, 2),
                            "overlap_pct_div_bp_pct_naive": round(naive_ratio, 2) if not math.isnan(naive_ratio) else "",
                        }
                    )
                    if unit_name in ("footprint_interval", "midpoint_1bp") and tid in ("any_primary_dnase", "epo20d_hspc_dnase", "any_primary_gata1", "pb_male_polr2a"):
                        n_p = len(prom_idx)
                        k_p = len(hits[tid] & prom_idx)
                        n_d = n - n_p
                        k_d = len(hits[tid] - prom_idx)
                        strata_rows.append(
                            {
                                "group_id": label,
                                "unit": unit_name,
                                "target_track": tid,
                                "n_proximal": n_p,
                                "k_proximal": k_p,
                                "pct_proximal": round(100.0 * k_p / n_p, 2) if n_p else "",
                                "n_distal": n_d,
                                "k_distal": k_d,
                                "pct_distal": round(100.0 * k_d / n_d, 2) if n_d else "",
                                "promoter_share_pct": round(100.0 * n_p / n, 2),
                            }
                        )

        # 5. Empirical 100x shuffle on K562_FOODIE_raw (autosomes, 59,713)
        shuffle_targets = {tid: track_beds[tid] for tid in ("any_primary_dnase", "fetal_dnase_union", "epo20d_hspc_dnase", "any_primary_gata1", "pb_male_polr2a")}
        k562_obs = {tid: len(gw_hits_cache[("K562_FOODIE_raw", "footprint_interval")][tid]) for tid in shuffle_targets}
        print(f"Running {N_SHUFFLES}x bedtools shuffle (-chrom -excl hg38 N-gaps) on {gw_n_cache['K562_FOODIE_raw']:,} autosome K562 footprints...")
        shuffle_rows = run_empirical_shuffle(
            tmpd / "q_K562_FOODIE_raw_footprint_interval.bed",
            gw_n_cache["K562_FOODIE_raw"],
            shuffle_targets,
            genome_p,
            gaps_p,
            k562_obs,
            n_shuffles=N_SHUFFLES,
        )

        # 6. Evaluate S1 (210) & S2 (44) across footprint_interval, midpoint_1bp, variant_ref_span, variant_anchor_1bp
        s1_unit_segs = {
            "footprint_interval": [(r["chrom"], r["fp_start0"], r["fp_end0"]) for r in s1_rows],
            "midpoint_1bp": to_midpoints([(r["chrom"], r["fp_start0"], r["fp_end0"]) for r in s1_rows]),
            "fixed_25bp": to_fixed_25bp([(r["chrom"], r["fp_start0"], r["fp_end0"]) for r in s1_rows]),
            "variant_ref_span": [(r["chrom"], r["pos0"], r["ref_end0"]) for r in s1_rows],
            "variant_anchor_1bp": [(r["chrom"], r["pos0"], r["pos1"]) for r in s1_rows],
        }
        s1_hits: dict[str, dict[str, set[int]]] = {}
        s1_prom: dict[str, set[int]] = {}
        for u_name, u_segs in s1_unit_segs.items():
            b = tmpd / f"s1_{u_name}.bed"
            write_bed4(u_segs, b)
            s1_prom[u_name] = bedtools_overlap_indices(b, prom_bed)
            h = {tid: bedtools_overlap_indices(b, track_beds[tid]) for tid in target_ids}
            h["fetal_dnase_both"] = h["fetal_dnase_1"] & h["fetal_dnase_2"]
            s1_hits[u_name] = h

        # Build deduplicated index sets
        s1_all = list(range(len(s1_rows)))
        s2_all = [i for i in s1_all if s1_rows[i]["in_S2"]]
        # Unique footprints in S2 (42)
        seen_fp = set()
        s2_uniq_fp = []
        for i in s2_all:
            if s1_rows[i]["fp_id"] not in seen_fp:
                seen_fp.add(s1_rows[i]["fp_id"])
                s2_uniq_fp.append(i)
        assert len(s2_uniq_fp) == 42

        # Unique footprints in S1 excluding S2 (164 unique footprints)
        s2_fp_ids = {s1_rows[i]["fp_id"] for i in s2_all}
        seen_s1_rest = set()
        s1_rest_uniq_fp = []
        for i in s1_all:
            fid = s1_rows[i]["fp_id"]
            if fid not in s2_fp_ids and fid not in seen_s1_rest:
                seen_s1_rest.add(fid)
                s1_rest_uniq_fp.append(i)

        # Unique footprints in Tier 1A/1B (7 total, 4 FOODIE_only by REF-span)
        t1_rows = [i for i in s2_all if s1_rows[i]["tier"].startswith(("Tier1A", "Tier1B"))]
        seen_t1 = set()
        t1_uniq_fp = []
        for i in t1_rows:
            if s1_rows[i]["fp_id"] not in seen_t1:
                seen_t1.add(s1_rows[i]["fp_id"])
                t1_uniq_fp.append(i)
        assert len(t1_uniq_fp) == 7

        t1_fonly_rows = [i for i in t1_rows if s1_rows[i]["partition_ref"] == "FOODIE_only"]
        seen_t1_fo = set()
        t1_fonly_uniq_fp = []
        for i in t1_fonly_rows:
            if s1_rows[i]["fp_id"] not in seen_t1_fo:
                seen_t1_fo.add(s1_rows[i]["fp_id"])
                t1_fonly_uniq_fp.append(i)
        assert len(t1_fonly_uniq_fp) == 4

        # Merged overlapping genomic locus deduplication for S2 (41 independent regions)
        # Merge overlapping (chrom, loc_s, loc_e) windows across S2; keep one representative (highest-priority tier) per merged region
        by_chr_loc = defaultdict(list)
        for i in s2_all:
            r = s1_rows[i]
            by_chr_loc[r["chrom"]].append((r["loc_s"], r["loc_e"], i))
        s2_region_clusters: list[list[int]] = []
        for c in sorted(by_chr_loc):
            items = sorted(by_chr_loc[c])
            cs, ce, members = items[0][0], items[0][1], [items[0][2]]
            for ls, le, idx in items[1:]:
                if ls <= ce:
                    ce = max(ce, le)
                    members.append(idx)
                else:
                    s2_region_clusters.append(members)
                    cs, ce, members = ls, le, [idx]
            s2_region_clusters.append(members)
        print(f"S2 merged non-overlapping genomic regions: {len(s2_region_clusters)} (from 44 rows / 42 unique footprints)")

        var_groups = [
            ("S1_all_210", s1_all),
            ("S1_FOODIE_only_129", [i for i in s1_all if s1_rows[i]["partition_ref"] == "FOODIE_only"]),
            ("S1_Shared_F_D_81", [i for i in s1_all if s1_rows[i]["partition_ref"] == "Shared_F_D"]),
            ("S1_excl_S2_uniq_fp", s1_rest_uniq_fp),
            ("S2_all_44", s2_all),
            ("S2_FOODIE_only_25_ref", [i for i in s2_all if s1_rows[i]["partition_ref"] == "FOODIE_only"]),
            ("S2_Shared_F_D_19_ref", [i for i in s2_all if s1_rows[i]["partition_ref"] == "Shared_F_D"]),
            ("S2_unique_footprints_42", s2_uniq_fp),
            ("S2_unique_fp_FOODIE_only_fullfp_20", [i for i in s2_uniq_fp if not s1_rows[i]["fp_overlaps_dnase"]]),
            ("S2_unique_fp_Shared_fullfp_22", [i for i in s2_uniq_fp if s1_rows[i]["fp_overlaps_dnase"]]),
            ("S2_Tier1AB_8_rows", t1_rows),
            ("S2_Tier1AB_7_uniq_fp", t1_uniq_fp),
            ("S2_Tier1AB_FOODIE_only_5_rows", t1_fonly_rows),
            ("S2_Tier1AB_FOODIE_only_4_uniq_fp", t1_fonly_uniq_fp),
            ("S2_Tier2AB_36_rows", [i for i in s2_all if s1_rows[i]["tier"].startswith(("Tier2A", "Tier2B"))]),
        ]

        var_counts_cache: dict[tuple[str, str, str], tuple[int, int]] = {}
        var_strata_cache: dict[tuple[str, str, str], tuple[int, int, int, int]] = {}

        for gname, idxs in var_groups:
            n = len(idxs)
            idx_set = set(idxs)
            is_uniq_fp_group = any(tok in gname for tok in ("uniq_fp", "unique_footprints", "unique_fp"))
            for u_name in ("footprint_interval", "midpoint_1bp", "fixed_25bp", "variant_ref_span", "variant_anchor_1bp"):
                if is_uniq_fp_group and u_name.startswith("variant"):
                    continue
                prom_sub = idx_set & s1_prom[u_name]
                med_w = (
                    float(np.median([s1_rows[i]["fp_end0"] - s1_rows[i]["fp_start0"] for i in idxs]))
                    if u_name == "footprint_interval"
                    else (25.0 if u_name == "fixed_25bp" else 1.0)
                )
                for tid in target_ids + ["fetal_dnase_both"]:
                    hit_sub = idx_set & s1_hits[u_name][tid]
                    k = len(hit_sub)
                    lo, hi = wilson_ci(k, n)
                    base_frac = track_auto_frac.get(tid, float("nan"))
                    naive_ratio = (k / n) / base_frac if (n > 0 and not math.isnan(base_frac) and base_frac > 0) else float("nan")
                    var_counts_cache[(gname, u_name, tid)] = (k, n)
                    n_p = len(prom_sub)
                    k_p = len(hit_sub & prom_sub)
                    n_d = n - n_p
                    k_d = len(hit_sub - prom_sub)
                    var_strata_cache[(gname, u_name, tid)] = (k_p, n_p, k_d, n_d)
                    summary_rows.append(
                        {
                            "group_type": "candidate_variants",
                            "group_id": gname,
                            "unit": u_name,
                            "n_total": n,
                            "median_query_width_bp": med_w,
                            "promoter_pct": round(100.0 * n_p / n, 2),
                            "target_track": tid,
                            "n_overlap": k,
                            "pct_overlap": round(100.0 * k / n, 2),
                            "ci95_low_pct": round(100.0 * lo, 2),
                            "ci95_high_pct": round(100.0 * hi, 2),
                            "overlap_pct_div_bp_pct_naive": round(naive_ratio, 2) if not math.isnan(naive_ratio) else "",
                        }
                    )
                    if u_name in ("footprint_interval", "midpoint_1bp") and tid in ("any_primary_dnase", "epo20d_hspc_dnase", "any_primary_gata1", "pb_male_polr2a"):
                        strata_rows.append(
                            {
                                "group_id": gname,
                                "unit": u_name,
                                "target_track": tid,
                                "n_proximal": n_p,
                                "k_proximal": k_p,
                                "pct_proximal": round(100.0 * k_p / n_p, 2) if n_p else "",
                                "n_distal": n_d,
                                "k_distal": k_d,
                                "pct_distal": round(100.0 * k_d / n_d, 2) if n_d else "",
                                "promoter_share_pct": round(100.0 * n_p / n, 2),
                            }
                        )

        # Also evaluate S2 merged non-overlapping regions (41 clusters; hit if ANY member footprint overlaps)
        n_reg = len(s2_region_clusters)
        for tid in ("any_primary_dnase", "epo20d_hspc_dnase", "any_primary_gata1", "pb_male_polr2a"):
            k_reg = sum(1 for cl in s2_region_clusters if any(i in s1_hits["footprint_interval"][tid] for i in cl))
            lo, hi = wilson_ci(k_reg, n_reg)
            summary_rows.append(
                {
                    "group_type": "candidate_regions_dedup",
                    "group_id": f"S2_merged_regions_{n_reg}",
                    "unit": "region_any_member_fp",
                    "n_total": n_reg,
                    "median_query_width_bp": "",
                    "promoter_pct": "",
                    "target_track": tid,
                    "n_overlap": k_reg,
                    "pct_overlap": round(100.0 * k_reg / n_reg, 2),
                    "ci95_low_pct": round(100.0 * lo, 2),
                    "ci95_high_pct": round(100.0 * hi, 2),
                    "overlap_pct_div_bp_pct_naive": "",
                }
            )

        # Per-variant detail table for all 44 S2 rows
        s2_detail_rows = []
        for i in s2_all:
            r = s1_rows[i]
            d = {
                "rsid": r["rsid"],
                "variant_key": r["variant_key"],
                "trait": r["trait"],
                "locus_id": r["locus_id"],
                "fp_id": r["fp_id"],
                "tier": r["tier"],
                "partition_ref_span": r["partition_ref"],
                "in_dnase_anchor1bp": int(r["in_dnase_anchor1bp"]),
                "fp_overlaps_dnase_matched": int(r["fp_overlaps_dnase"]),
                "in_promoter_tss_pm2kb": int(i in s1_prom["footprint_interval"]),
                "chrom": r["chrom"],
                "pos1": r["pos1"],
                "fp_start0": r["fp_start0"],
                "fp_end0": r["fp_end0"],
                "fp_len_bp": r["fp_end0"] - r["fp_start0"],
            }
            for tid in target_ids + ["fetal_dnase_both"]:
                d[f"fp_{tid}"] = int(i in s1_hits["footprint_interval"][tid])
                d[f"mid_{tid}"] = int(i in s1_hits["midpoint_1bp"][tid])
                d[f"ref_{tid}"] = int(i in s1_hits["variant_ref_span"][tid])
            s2_detail_rows.append(d)

        # 7. Stratified (Promoter vs Distal) + CMH + Pooled Fisher tests (all mutually exclusive where applicable)
        def get_strata_counts(spec, unit_name, tid):
            if spec[0] == "gw":
                lbl = spec[1]
                n = gw_n_cache[lbl]
                prom = gw_prom_cache[(lbl, unit_name)]
                hits = gw_hits_cache[(lbl, unit_name)][tid]
                k_p = len(hits & prom)
                n_p = len(prom)
                k_d = len(hits - prom)
                n_d = n - n_p
                return k_p, n_p, k_d, n_d
            else:
                return var_strata_cache[(spec[1], unit_name, tid)]

        strat_comparisons = [
            ("K562_FOODIE_raw_vs_GM12878_FOODIE_raw", ("gw", "K562_FOODIE_raw"), ("gw", "GM12878_FOODIE_raw")),
            ("K562_FOODIE_raw_vs_HepG2_FOODIE_raw", ("gw", "K562_FOODIE_raw"), ("gw", "HepG2_FOODIE_raw")),
            ("K562_FOODIE_FP10_vs_cFOOT_matched_FP10", ("gw", "K562_FOODIE_FP10"), ("gw", "K562_cFOOT_matched_FP10")),
            ("K562_FOODIE_FP10_vs_DNaseFP_matched_FP10", ("gw", "K562_FOODIE_FP10"), ("gw", "K562_DNaseFP_matched_FP10")),
            ("K562_3part_FOODIE_only_vs_DNaseFP_only", ("gw", "K562_3part_FOODIE_only"), ("gw", "K562_3part_DNaseFP_only")),
            ("S2_42uniq_vs_K562_raw_excl_S2", ("var", "S2_unique_footprints_42"), ("gw", "K562_FOODIE_raw_excl_S2")),
            ("S2_44rows_vs_K562_raw_excl_S2", ("var", "S2_all_44"), ("gw", "K562_FOODIE_raw_excl_S2")),
            ("S2_42uniq_vs_S1_excl_S2_uniq", ("var", "S2_unique_footprints_42"), ("var", "S1_excl_S2_uniq_fp")),
            ("S2_FOODIE_only_25ref_vs_K562_raw_Fonly_excl_S2", ("var", "S2_FOODIE_only_25_ref"), ("gw", "K562_FOODIE_raw_FOODIE_only_excl_S2")),
            ("S2_uniq_fullfp_Fonly_20_vs_K562_raw_Fonly_excl_S2", ("var", "S2_unique_fp_FOODIE_only_fullfp_20"), ("gw", "K562_FOODIE_raw_FOODIE_only_excl_S2")),
            ("S2_FOODIE_only_25ref_vs_S2_Shared_19ref", ("var", "S2_FOODIE_only_25_ref"), ("var", "S2_Shared_F_D_19_ref")),
            ("S2_uniq_fullfp_Fonly_20_vs_Shared_22", ("var", "S2_unique_fp_FOODIE_only_fullfp_20"), ("var", "S2_unique_fp_Shared_fullfp_22")),
            ("S1_210_vs_K562_raw_excl_S1", ("var", "S1_all_210"), ("gw", "K562_FOODIE_raw_excl_S1")),
        ]

        fisher_rows = []
        for cname, a_spec, b_spec in strat_comparisons:
            units_c = ["footprint_interval", "midpoint_1bp"]
            if cname in ("K562_FOODIE_raw_vs_GM12878_FOODIE_raw", "K562_FOODIE_FP10_vs_cFOOT_matched_FP10", "S2_42uniq_vs_K562_raw_excl_S2", "S2_uniq_fullfp_Fonly_20_vs_K562_raw_Fonly_excl_S2"):
                units_c.append("fixed_25bp")
            for unit_name in units_c:
                for tid in ("any_primary_dnase", "epo20d_hspc_dnase", "any_primary_gata1", "pb_male_polr2a"):
                    kp1, np1, kd1, nd1 = get_strata_counts(a_spec, unit_name, tid)
                    kp2, np2, kd2, nd2 = get_strata_counts(b_spec, unit_name, tid)
                    k1, n1 = kp1 + kd1, np1 + nd1
                    k2, n2 = kp2 + kd2, np2 + nd2
                    or_all, p_all = fisher_exact([[k1, n1 - k1], [k2, n2 - k2]], alternative="two-sided")
                    or_p, p_p = fisher_exact([[kp1, np1 - kp1], [kp2, np2 - kp2]], alternative="two-sided") if (np1 and np2) else (float("nan"), float("nan"))
                    or_d, p_d = fisher_exact([[kd1, nd1 - kd1], [kd2, nd2 - kd2]], alternative="two-sided") if (nd1 and nd2) else (float("nan"), float("nan"))
                    or_cmh, p_cmh = cmh_2x2xK([(kp1, np1 - kp1, kp2, np2 - kp2), (kd1, nd1 - kd1, kd2, nd2 - kd2)])
                    fisher_rows.append(
                        {
                            "comparison": cname,
                            "unit": unit_name,
                            "target_track": tid,
                            "A_k": k1,
                            "A_n": n1,
                            "A_pct": round(100.0 * k1 / n1, 2),
                            "B_k": k2,
                            "B_n": n2,
                            "B_pct": round(100.0 * k2 / n2, 2),
                            "pooled_OR": round(or_all, 3) if math.isfinite(or_all) else "inf",
                            "pooled_p": f"{p_all:.3e}" if p_all > 0 else "<1e-300",
                            "proximal_A_pct": round(100.0 * kp1 / np1, 2) if np1 else "",
                            "proximal_B_pct": round(100.0 * kp2 / np2, 2) if np2 else "",
                            "proximal_OR": round(or_p, 3) if math.isfinite(or_p) else "inf",
                            "proximal_p": (f"{p_p:.3e}" if p_p > 0 else "<1e-300") if not math.isnan(p_p) else "",
                            "distal_A_pct": round(100.0 * kd1 / nd1, 2) if nd1 else "",
                            "distal_B_pct": round(100.0 * kd2 / nd2, 2) if nd2 else "",
                            "distal_OR": round(or_d, 3) if math.isfinite(or_d) else "inf",
                            "distal_p": (f"{p_d:.3e}" if p_d > 0 else "<1e-300") if not math.isnan(p_d) else "",
                            "cmh_OR": round(or_cmh, 3) if math.isfinite(or_cmh) else "inf",
                            "cmh_p": (f"{p_cmh:.3e}" if p_cmh > 0 else "<1e-300") if not math.isnan(p_cmh) else "",
                        }
                    )

        # Write all 6 derived TSVs
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        for fname, rows in [
            ("primary_erythroid_track_catalog.tsv", track_meta_rows),
            ("primary_erythroid_systematic_overlap_summary.tsv", summary_rows),
            ("primary_erythroid_promoter_distal_strata.tsv", strata_rows),
            ("primary_erythroid_empirical_shuffle_null.tsv", shuffle_rows),
            ("primary_erythroid_systematic_fisher_tests.tsv", fisher_rows),
            ("primary_erythroid_S2_44_per_variant_overlap.tsv", s2_detail_rows),
        ]:
            out_p = OUT_DIR / fname
            with open(out_p, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
                w.writeheader()
                w.writerows(rows)
            print(f"Wrote {out_p} ({len(rows)} rows)")

        print("\n=== EMPIRICAL SHUFFLE NULL (100x, -chrom -excl hg38 N-gaps) ===")
        for r in shuffle_rows:
            print(f"  {r['target_track']:18s}: obs={r['obs_overlap_pct']:6.2f}% vs null={r['null_mean_pct']:.3f}% +/- {r['null_sd_pct']:.3f}% -> empirical fold={r['empirical_fold_enrichment']:5.2f}x (p={r['empirical_p_one_sided']})")

        print("\n=== KEY STRATIFIED TESTS (footprint_interval, autosomes, mutually exclusive) ===")
        for r in fisher_rows:
            if r["unit"] == "footprint_interval" and r["target_track"] in ("any_primary_dnase", "any_primary_gata1"):
                print(
                    f"  {r['comparison']:46s} | {r['target_track']:17s} | "
                    f"all={r['A_pct']:5.1f}% vs {r['B_pct']:5.1f}% (OR={str(r['pooled_OR']):>6s}) | "
                    f"prox={str(r['proximal_A_pct']):>5s}% vs {str(r['proximal_B_pct']):>5s}% (OR={str(r['proximal_OR']):>6s}) | "
                    f"dist={str(r['distal_A_pct']):>5s}% vs {str(r['distal_B_pct']):>5s}% (OR={str(r['distal_OR']):>6s}, p={r['distal_p']}) | CMH={r['cmh_OR']}"
                )


if __name__ == "__main__":
    main()
