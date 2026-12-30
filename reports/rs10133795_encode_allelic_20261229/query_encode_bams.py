#!/usr/bin/env python3
"""Download temporary ENCODE K562 GRCh38 BAMs, extract exact pileups at rs10133795 (+ proxies), and clean up immediately."""

from __future__ import annotations

import csv
import os
import subprocess
import tempfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pysam

OUT_DIR = Path("reports/rs10133795_encode_allelic_20261229")

POSITIONS = [
    ("rs10133795", "chr14", 23280407, "A", "T"),
    ("rs10136270_proxy", "chr14", 23280365, "T", "C"),
    ("rs10144278_proxy", "chr14", 23280386, "G", "A"),
]

TARGET_BAMS = [
    # Cited Snyder GATA1 (ENCSR000EFT)
    ("GATA1", "ENCSR000EFT", "Snyder (cited)", "1", "ENCFF844WTT", "https://encode-public.s3.amazonaws.com/2020/12/27/edfaa343-703f-4a4c-bea0-f6f2c3e2669e/ENCFF844WTT.bam"),
    ("GATA1", "ENCSR000EFT", "Snyder (cited)", "2", "ENCFF729MTL", "https://encode-public.s3.amazonaws.com/2020/12/27/255afd37-0501-4672-95d3-c9a4cb37ea18/ENCFF729MTL.bam"),
    # Farnham GATA1 (ENCSR000EWM)
    ("GATA1", "ENCSR000EWM", "Farnham", "1", "ENCFF046XWJ", "https://encode-public.s3.amazonaws.com/2021/01/01/271aecef-7f26-400e-b8f4-ac251975dd80/ENCFF046XWJ.bam"),
    ("GATA1", "ENCSR000EWM", "Farnham", "2", "ENCFF773OHD", "https://encode-public.s3.amazonaws.com/2021/01/01/74229ad2-5af4-4a05-b353-18eb4a6dfca7/ENCFF773OHD.bam"),
    # Farnham GATA2 (ENCSR000EWG; note: distinct from ENCSR257RKC / ENCFF772OKO peak cited in S3)
    ("GATA2", "ENCSR000EWG", "Farnham (not S3 ENCSR257RKC)", "1", "ENCFF325NYZ", "https://encode-public.s3.amazonaws.com/2020/12/10/a24f026b-d58f-4594-bc24-95a8566f6589/ENCFF325NYZ.bam"),
    ("GATA2", "ENCSR000EWG", "Farnham (not S3 ENCSR257RKC)", "2", "ENCFF231POZ", "https://encode-public.s3.amazonaws.com/2020/12/10/e1fc846d-a4df-4593-89bf-dadfd63e209f/ENCFF231POZ.bam"),
    # Cited Snyder TAL1 (ENCSR000EHB)
    ("TAL1", "ENCSR000EHB", "Snyder (cited)", "1", "ENCFF120LWE", "https://encode-public.s3.amazonaws.com/2020/12/27/afd702e6-53da-4574-9ba9-dc215101c6e5/ENCFF120LWE.bam"),
    ("TAL1", "ENCSR000EHB", "Snyder (cited)", "2", "ENCFF273AEC", "https://encode-public.s3.amazonaws.com/2020/12/27/d2090979-8846-4973-924c-65e90f3fc814/ENCFF273AEC.bam"),
    # Matched Snyder Input Control (ENCSR000EHM)
    ("Input_Control", "ENCSR000EHM", "Snyder (ctrl)", "1", "ENCFF769RAH", "https://encode-public.s3.amazonaws.com/2020/10/27/12445fd5-c6a2-4777-bbf4-652dcd3c0069/ENCFF769RAH.bam"),
    ("Input_Control", "ENCSR000EHM", "Snyder (ctrl)", "2", "ENCFF147YPF", "https://encode-public.s3.amazonaws.com/2020/10/27/600cb8ed-1eff-4d85-a2f6-e85065518102/ENCFF147YPF.bam"),
    # Cited Myers HMBOX1 (ENCSR757IIU, rep2)
    ("HMBOX1", "ENCSR757IIU", "Myers (cited)", "2", "ENCFF683CSM", "https://encode-public.s3.amazonaws.com/2021/02/04/1e82c6f1-8702-4cbd-a8d2-60c63923c5ca/ENCFF683CSM.bam"),
]


def process_one(item: tuple[str, str, str, str, str, str]) -> dict:
    target, exp, lab, rep, acc, url = item
    clean_env = {k: v for k, v in os.environ.items() if "proxy" not in k.lower()}
    with tempfile.TemporaryDirectory(prefix=f"enc_{acc}_") as td:
        bam_path = Path(td) / f"{acc}.bam"
        subprocess.run(["curl", "--noproxy", "*", "-fsSL", "-o", str(bam_path), url], env=clean_env, check=True, timeout=600)
        subprocess.run(["samtools", "index", "-@", "2", str(bam_path)], check=True, timeout=120)

        results = {}
        with pysam.AlignmentFile(str(bam_path), "rb") as af:
            for label, chrom, pos1, ref, alt in POSITIONS:
                pos0 = pos1 - 1
                counts = Counter()
                strand_counts = Counter()
                all_counts = Counter()
                missing_qual = 0
                other_details = []
                for col in af.pileup(
                    chrom, pos0, pos0 + 1,
                    truncate=True, min_base_quality=0, min_mapping_quality=0,
                    ignore_overlaps=True, stepper="nofilter", max_depth=100000
                ):
                    if col.reference_pos != pos0:
                        continue
                    for pr in col.pileups:
                        if pr.is_del or pr.is_refskip or pr.query_position is None:
                            continue
                        al = pr.alignment
                        if al.is_unmapped or al.is_secondary or al.is_supplementary or al.is_duplicate or al.is_qcfail:
                            continue
                        base = al.query_sequence[pr.query_position].upper()
                        all_counts[base] += 1
                        if al.query_qualities is None:
                            missing_qual += 1
                            continue  # Exclude reads with missing base qualities from q20 counts
                        q = al.query_qualities[pr.query_position]
                        if al.mapping_quality >= 20 and q >= 20:
                            counts[base] += 1
                            st = "-" if al.is_reverse else "+"
                            strand_counts[(base, st)] += 1
                            if base not in (ref, alt):
                                other_details.append(f"{base}(st={st},qpos={pr.query_position},bq={q})")
                other_q20 = sum(v for b, v in counts.items() if b not in (ref, alt))
                results[label] = {
                    "depth_q20": sum(counts.values()),
                    "depth_raw": sum(all_counts.values()),
                    "missing_qual": missing_qual,
                    "A": counts["A"], "T": counts["T"], "C": counts["C"], "G": counts["G"],
                    "other_q20": other_q20,
                    "other_detail": ";".join(other_details) if other_details else "none",
                    "A_raw": all_counts["A"], "T_raw": all_counts["T"],
                    "ref_plus": strand_counts[(ref, "+")], "ref_minus": strand_counts[(ref, "-")],
                    "alt_plus": strand_counts[(alt, "+")], "alt_minus": strand_counts[(alt, "-")],
                }

    r0 = results["rs10133795"]
    r1 = results["rs10136270_proxy"]
    r2 = results["rs10144278_proxy"]
    tot_at = r0["A"] + r0["T"]
    tot_all = r0["depth_q20"]
    return {
        "target": target,
        "experiment": exp,
        "lab": lab,
        "bio_rep": rep,
        "file_acc": acc,
        "rs10133795_depth_q20": tot_all,
        "rs10133795_depth_raw": r0["depth_raw"],
        "rs10133795_A_ref": r0["A"],
        "rs10133795_T_alt": r0["T"],
        "rs10133795_other_q20": r0["other_q20"],
        "rs10133795_other_detail": r0["other_detail"],
        "rs10133795_A_raw": r0["A_raw"],
        "rs10133795_T_raw": r0["T_raw"],
        "rs10133795_T_frac_AT": f"{r0['T']/tot_at:.3f}" if tot_at > 0 else "NA",
        "rs10133795_T_frac_all": f"{r0['T']/tot_all:.3f}" if tot_all > 0 else "NA",
        "rs10133795_A_strand": f"+{r0['ref_plus']}/-{r0['ref_minus']}",
        "rs10133795_T_strand": f"+{r0['alt_plus']}/-{r0['alt_minus']}",
        "rs10136270_T_ref": r1["T"],
        "rs10136270_C_alt": r1["C"],
        "rs10144278_G_ref": r2["G"],
        "rs10144278_A_alt": r2["A"],
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(process_one, item): item for item in TARGET_BAMS}
        for fut in as_completed(futs):
            item = futs[fut]
            try:
                r = fut.result()
                rows.append(r)
                print(
                    f"DONE {r['target']:13s} {r['experiment']} rep{r['bio_rep']} {r['file_acc']} | "
                    f"rs10133795(q20) A={r['rs10133795_A_ref']} T={r['rs10133795_T_alt']} other={r['rs10133795_other_q20']} "
                    f"({r['rs10133795_other_detail']}) | p365 T={r['rs10136270_T_ref']}/C={r['rs10136270_C_alt']} | "
                    f"p386 G={r['rs10144278_G_ref']}/A={r['rs10144278_A_alt']}",
                    flush=True,
                )
            except Exception as e:
                print(f"FAIL {item[0]} {item[4]}: {e}", flush=True)

    order = {x[4]: i for i, x in enumerate(TARGET_BAMS)}
    rows.sort(key=lambda r: order[r["file_acc"]])
    out_tsv = OUT_DIR / "encode_k562_rs10133795_allelic_counts.tsv"
    if rows:
        with out_tsv.open("wt", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(f"\nWrote {out_tsv} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
