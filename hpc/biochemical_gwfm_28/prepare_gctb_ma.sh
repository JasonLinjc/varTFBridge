#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 TRAITS_TSV HM3_HG38_MAP OUTPUT_ROOT" >&2
    exit 2
fi

TRAITS_TSV=$1
HM3_MAP=$2
OUTPUT_ROOT=$3
TASK_INDEX="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"

[[ -s "$TRAITS_TSV" ]] || { echo "Missing $TRAITS_TSV" >&2; exit 1; }
[[ -s "$HM3_MAP" ]] || { echo "Missing $HM3_MAP" >&2; exit 1; }

task_line=$(awk -F '\t' -v i="$TASK_INDEX" '
    NR > 1 && $1 == i {print; found=1; exit}
    END {if (!found) exit 1}
' "$TRAITS_TSV")
IFS=$'\t' read -r task_id trait source_file <<< "$task_line"

[[ -s "$source_file" ]] || { echo "Missing $source_file" >&2; exit 1; }
mkdir -p "$OUTPUT_ROOT/input_ma" "$OUTPUT_ROOT/qc"
output_file="$OUTPUT_ROOT/input_ma/${trait}.gwas.ma"
qc_file="$OUTPUT_ROOT/qc/${trait}.prepare.tsv"

if [[ -s "$output_file" && -s "$qc_file" ]]; then
    rows=$(awk 'END {print NR - 1}' "$output_file")
    if [[ "$rows" -gt 100000 ]]; then
        echo "Reusing $output_file ($rows variants)"
        exit 0
    fi
fi

expected_header=$'trait\tID\tCHROM\tGENPOS\tALLELE0\tALLELE1\tA1FREQ\tINFO\tN\tBETA\tSE\tCHISQ\tLOG10P\tp_regenie\tMAC\tmask'
observed_header=$(head -n 1 "$source_file")
[[ "$observed_header" == "$expected_header" ]] || {
    echo "Unexpected REGENIE header in $source_file" >&2
    printf 'Observed: %s\n' "$observed_header" >&2
    exit 1
}

tmp_output="${output_file}.tmp.$$"
tmp_qc="${qc_file}.tmp.$$"
trap 'rm -f "$tmp_output" "$tmp_qc"' EXIT

# The shared map contains hg38 coordinates and the hg19 GCTB-reference rsID/
# allele pair. Restricting the observed summary statistics to these high-quality
# HapMap3 anchors gives GCTB a well-aligned input for --impute-summary.
awk -v qc="$tmp_qc" 'BEGIN {FS=OFS="\t"}
    NR == FNR {
        key = $1 SUBSEP $2
        map_snp[key] = $3
        map_a1[key] = toupper($4)
        map_a2[key] = toupper($5)
        next
    }
    FNR == 1 {
        print "SNP", "A1", "A2", "freq", "b", "se", "p", "N"
        next
    }
    {
        total++
        chrom = $3
        sub(/^chr/, "", chrom)
        pos = $4 + 0
        if (chrom !~ /^[0-9]+$/ || chrom < 1 || chrom > 22) {non_autosome++; next}
        if (chrom == 6 && pos >= 25000000 && pos <= 34000000) {mhc++; next}
        if (($8 + 0) < 0.9) {low_info++; next}
        if (($7 + 0) <= 0.01 || ($7 + 0) >= 0.99) {maf++; next}
        if (($9 + 0) <= 0 || ($11 + 0) <= 0) {bad_numeric++; next}

        key = chrom SUBSEP pos
        if (!(key in map_snp)) {not_hm3++; next}
        a1 = toupper($6)
        a2 = toupper($5)
        r1 = map_a1[key]
        r2 = map_a2[key]
        if (!((a1 == r1 && a2 == r2) || (a1 == r2 && a2 == r1))) {allele_mismatch++; next}
        pair = a1 a2
        if (pair == "AT" || pair == "TA" || pair == "CG" || pair == "GC") {ambiguous++; next}
        snp = map_snp[key]
        if (seen[snp]++) {duplicate++; next}

        p = $14
        if (p == "NA" || p == "nan" || p == "NaN" || p == "") {bad_numeric++; next}
        print snp, a1, a2, $7, $10, $11, p, $9
        kept++
    }
    END {
        print "metric", "count" > qc
        print "source_rows", total + 0 >> qc
        print "retained_hm3", kept + 0 >> qc
        print "non_autosome", non_autosome + 0 >> qc
        print "mhc", mhc + 0 >> qc
        print "low_info", low_info + 0 >> qc
        print "maf_outside_0.01_0.99", maf + 0 >> qc
        print "bad_numeric", bad_numeric + 0 >> qc
        print "not_hm3", not_hm3 + 0 >> qc
        print "allele_mismatch", allele_mismatch + 0 >> qc
        print "strand_ambiguous", ambiguous + 0 >> qc
        print "duplicate_snp", duplicate + 0 >> qc
    }
' "$HM3_MAP" "$source_file" > "$tmp_output"

rows=$(awk 'END {print NR - 1}' "$tmp_output")
[[ "$rows" -gt 100000 ]] || {
    echo "Too few retained variants for $trait: $rows" >&2
    exit 1
}

mv "$tmp_output" "$output_file"
mv "$tmp_qc" "$qc_file"
trap - EXIT
echo "Prepared $trait with $rows HapMap3 variants: $output_file"
