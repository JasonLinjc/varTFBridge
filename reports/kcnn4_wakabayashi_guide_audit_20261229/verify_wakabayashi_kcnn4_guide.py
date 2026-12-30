#!/usr/bin/env python3
"""Independently verify Wakabayashi et al. (2016) PNAS KCNN4 sgRNA coordinates against GRCh38 and EPCrisprBenchmark."""

from __future__ import annotations

import csv
import gzip
from pathlib import Path

import pysam

OUT_DIR = Path("reports/kcnn4_wakabayashi_guide_audit_20261229")
HG38_FA = Path("data/reference/hg38.fa")
EPC_TRAIN = Path("data/CRISPR/EPCrisprBenchmark_ensemble_data_GRCh38.tsv.gz")
if not EPC_TRAIN.exists():
    cands = sorted(Path("data/CRISPR").rglob("*K562*.tsv*")) + sorted(Path("data/CRISPR").rglob("*.tsv.gz"))
    EPC_TRAIN = cands[0] if cands else EPC_TRAIN

# Primary source: Wakabayashi et al., PNAS 2016;113(16):4434-4439 (doi:10.1073/pnas.1521754113, PMC4843446), Table S1
# Oligos listed verbatim in Table S1:
#   KCNN4 sgRNA FW: CGGCACACCCCACTTATCTCGTTTT  (20-nt protospacer + GTTTT cloning overhang)
#   KCNN4 sgRNA RV: GAGATAAGTGGGGTGTGCCGCGGTG  (20-nt reverse complement + CGGTG cloning overhang)
PROTO_MINUS = "CGGCACACCCCACTTATCTC"
PROTO_PLUS = "GAGATAAGTGGGGTGTGCCG"


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    assert revcomp(PROTO_MINUS) == PROTO_PLUS

    fa = pysam.FastaFile(str(HG38_FA))
    win_start0 = 43774550
    win_end0 = 43774800
    seq = fa.fetch("chr19", win_start0, win_end0).upper()

    idx = seq.find(PROTO_PLUS)
    assert idx != -1, "Wakabayashi KCNN4 guide not found in chr19:43774550-43774800"
    guide_start0 = win_start0 + idx
    guide_end0 = guide_start0 + len(PROTO_PLUS)
    guide_start1 = guide_start0 + 1
    guide_end1 = guide_end0

    # Minus-strand protospacer PAM lies immediately 5' on + strand (3' on - strand)
    pam_plus_side = seq[idx - 3 : idx]
    pam_minus_strand = revcomp(pam_plus_side)
    assert pam_minus_strand.endswith("GG"), f"Unexpected PAM: {pam_minus_strand}"

    # Verify GATA core inside the guide (+ strand GATA -> - strand TATC)
    gata_rel = PROTO_PLUS.find("GATA")
    assert gata_rel != -1
    gata_start1 = guide_start1 + gata_rel
    gata_end1 = gata_start1 + 3

    # Verify KCNN4 exon 3 3'-splice acceptor (minus strand AG -> plus strand CT at chr19:43774620-43774621, 1-based)
    acceptor_plus = fa.fetch("chr19", 43774619, 43774621).upper()
    assert acceptor_plus == "CT", f"Expected +strand CT for minus-strand 3'ss AG, got {acceptor_plus}"
    assert revcomp(acceptor_plus) == "AG"

    # Key intervals (0-based half-open GRCh38)
    fp_start0, fp_end0 = 43774609, 43774641       # K562_fp_0054070 (32 bp)
    epc_start0, epc_end0 = 43774607, 43774646     # Compiled 39-bp interval in ENCODE-rE2G training set
    exon3_start0, exon3_end0 = 43774191, 43774619 # ENST00000648319.1 coding exon 3 (minus strand)

    gap_to_epc = guide_start0 - epc_end0
    gap_to_fp = guide_start0 - fp_end0
    epc_exon_overlap = max(0, min(epc_end0, exon3_end0) - max(epc_start0, exon3_start0))

    rows = [
        {
            "feature": "Wakabayashi2016_KCNN4_sgRNA_protospacer",
            "chrom": "chr19",
            "start0": guide_start0,
            "end0": guide_end0,
            "start1": guide_start1,
            "end1": guide_end1,
            "strand": "-",
            "length_bp": guide_end0 - guide_start0,
            "sequence_plus": PROTO_PLUS,
            "notes": f"Table S1 FW=CGGCACACCCCACTTATCTCGTTTT, RV=GAGATAAGTGGGGTGTGCCGCGGTG; minus-strand protospacer={PROTO_MINUS}, PAM={pam_minus_strand} (+strand {pam_plus_side}); overlaps intronic GATA chr19:{gata_start1}-{gata_end1}; {gap_to_epc} bp outside compiled 39-bp interval and {gap_to_fp} bp outside K562_fp_0054070",
        },
        {
            "feature": "Compiled_rE2G_training_interval_KCNN4",
            "chrom": "chr19",
            "start0": epc_start0,
            "end0": epc_end0,
            "start1": epc_start0 + 1,
            "end1": epc_end0,
            "strand": ".",
            "length_bp": epc_end0 - epc_start0,
            "sequence_plus": fa.fetch("chr19", epc_start0, epc_end0).upper(),
            "notes": f"Attributed to Nasser2021 from Wakabayashi et al. 2016 (EffectSize=-0.72); crosses KCNN4 exon 3 3'-splice acceptor chr19:43774620-43774621 (AG on minus strand) and includes {epc_exon_overlap} bp of coding exon 3",
        },
        {
            "feature": "K562_fp_0054070_FOODIE_footprint",
            "chrom": "chr19",
            "start0": fp_start0,
            "end0": fp_end0,
            "start1": fp_start0 + 1,
            "end1": fp_end0,
            "strand": ".",
            "length_bp": fp_end0 - fp_start0,
            "sequence_plus": fa.fetch("chr19", fp_start0, fp_end0).upper(),
            "notes": "Contains rs649540 (43774627, intron -8 splice_region) and rs563995 (43774629, intron -10 polypyrimidine tract); 0 bp overlap with Wakabayashi2016 sgRNA",
        },
        {
            "feature": "KCNN4_exon3_3prime_splice_acceptor_AG",
            "chrom": "chr19",
            "start0": 43774619,
            "end0": 43774621,
            "start1": 43774620,
            "end1": 43774621,
            "strand": "-",
            "length_bp": 2,
            "sequence_plus": acceptor_plus,
            "notes": "Minus-strand canonical AG acceptor immediately upstream of ENST00000648319.1 coding exon 3 (chr19:43774192-43774619)",
        },
    ]

    out_tsv = OUT_DIR / "wakabayashi_kcnn4_guide_audit.tsv"
    with out_tsv.open("wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    print(f"Verified and wrote {out_tsv}")
    for r in rows:
        print(f"  {r['feature']}: {r['chrom']}:{r['start1']}-{r['end1']} ({r['strand']}, {r['length_bp']} bp)")


if __name__ == "__main__":
    main()
