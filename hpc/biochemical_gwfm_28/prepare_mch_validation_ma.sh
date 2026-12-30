#!/usr/bin/env bash
set -euo pipefail

SOURCE_FILE="${SOURCE_FILE:-/__vartfbridge__/shared/GWAS_summary_download/ZJX/deMHC/mch_EUR_CELL_2020_deMHC.hg19.BOLT.txt}"
OUTPUT_ROOT="${OUTPUT_ROOT:-/__vartfbridge__/work/gctb_hg38_validation_mch_20260902}"
CORRECTED_N="${CORRECTED_N:-408112}"

[[ -s "$SOURCE_FILE" ]] || { echo "Missing $SOURCE_FILE" >&2; exit 1; }
mkdir -p "$OUTPUT_ROOT/input_ma" "$OUTPUT_ROOT/qc"
output_file="$OUTPUT_ROOT/input_ma/mch.gwas.ma"
qc_file="$OUTPUT_ROOT/qc/mch.prepare.tsv"

if [[ -s "$output_file" && -s "$qc_file" ]]; then
    rows=$(awk 'END {print NR - 1}' "$output_file")
    if [[ "$rows" -gt 1000000 ]]; then
        echo "Reusing $output_file ($rows SNPs)"
        exit 0
    fi
fi

tmp_output="${output_file}.tmp.$$"
tmp_qc="${qc_file}.tmp.$$"
trap 'rm -f "$tmp_output" "$tmp_qc"' EXIT

awk -v corrected_n="$CORRECTED_N" -v qc="$tmp_qc" 'BEGIN {FS=OFS="\t"}
    NR == 1 {
        for (i=1; i<=NF; i++) col[$i]=i
        required[1]="SNP"; required[2]="CHR"; required[3]="BP"
        required[4]="ALLELE1"; required[5]="ALLELE0"; required[6]="A1FREQ"
        required[7]="BETA"; required[8]="SE"; required[9]="P_BOLT_LMM"
        required[10]="INFO"
        for (i=1; i<=10; i++) if (!(required[i] in col)) {
            print "Missing required column: " required[i] > "/dev/stderr"; exit 2
        }
        print "SNP", "A1", "A2", "freq", "b", "se", "p", "N"
        next
    }
    {
        total++
        chrom=$(col["CHR"])+0
        pos=$(col["BP"])+0
        a1=toupper($(col["ALLELE1"]))
        a2=toupper($(col["ALLELE0"]))
        freq=$(col["A1FREQ"])+0
        info=$(col["INFO"])+0
        se=$(col["SE"])+0
        if (chrom < 1 || chrom > 22) {non_autosome++; next}
        if (chrom == 6 && pos >= 28477797 && pos <= 33448354) {mhc++; next}
        if (info <= 0.9) {low_info++; next}
        if (freq <= 0.01 || freq >= 0.99) {maf++; next}
        if (a1 !~ /^[ACGT]$/ || a2 !~ /^[ACGT]$/) {non_snp++; next}
        pair=a1 a2
        if (pair == "AT" || pair == "TA" || pair == "CG" || pair == "GC") {ambiguous++; next}
        if (se <= 0) {bad_numeric++; next}
        snp=$(col["SNP"])
        if (seen[snp]++) {duplicate++; next}
        print snp, a1, a2, $(col["A1FREQ"]), $(col["BETA"]), \
            $(col["SE"]), $(col["P_BOLT_LMM"]), corrected_n
        kept++
    }
    END {
        print "metric", "count" > qc
        print "source_rows", total+0 >> qc
        print "retained", kept+0 >> qc
        print "corrected_N", corrected_n >> qc
        print "non_autosome", non_autosome+0 >> qc
        print "mhc", mhc+0 >> qc
        print "low_info", low_info+0 >> qc
        print "maf_outside_0.01_0.99", maf+0 >> qc
        print "non_snp", non_snp+0 >> qc
        print "strand_ambiguous", ambiguous+0 >> qc
        print "bad_numeric", bad_numeric+0 >> qc
        print "duplicate_snp", duplicate+0 >> qc
    }
' "$SOURCE_FILE" > "$tmp_output"

rows=$(awk 'END {print NR - 1}' "$tmp_output")
[[ "$rows" -gt 1000000 ]] || { echo "Too few retained MCH SNPs: $rows" >&2; exit 1; }
mv "$tmp_output" "$output_file"
mv "$tmp_qc" "$qc_file"
trap - EXIT
echo "Prepared MCH validation input with $rows SNPs: $output_file"
