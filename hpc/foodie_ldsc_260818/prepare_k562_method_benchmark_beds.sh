#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 4 ]]; then
    echo "Usage: $0 DNASE_BED ATAC_BED DNASE_FP_BED ATAC_FP_BED" >&2
    exit 2
fi

RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
REPLICATE="${REPLICATE:-K562METHOD29EXT10}"
CHROM_SIZES="${CHROM_SIZES:-/__vartfbridge__/shared/databases/golden_path_hg38/hg38.chrom.sizes}"
BEDTOOLS="${BEDTOOLS:-/__vartfbridge__/shared/software/bedtools/2.31.0/bedtools}"
OUTPUT_DIR="$RUNS_ROOT/beds/$REPLICATE"
MANIFEST="$OUTPUT_DIR/manifest.tsv"

DNASE_BED="$1"
ATAC_BED="$2"
DNASE_FP_BED="$3"
ATAC_FP_BED="$4"

[[ -x "$BEDTOOLS" ]] || { echo "Missing bedtools: $BEDTOOLS" >&2; exit 1; }
[[ -s "$CHROM_SIZES" ]] || { echo "Missing chromosome sizes: $CHROM_SIZES" >&2; exit 1; }
for source_file in "$DNASE_BED" "$ATAC_BED" "$DNASE_FP_BED" "$ATAC_FP_BED"; do
    [[ -s "$source_file" ]] || { echo "Missing source BED: $source_file" >&2; exit 1; }
done
mkdir -p "$OUTPUT_DIR"

sha256_file() {
    sha256sum "$1" | awk '{print $1}'
}

prepare_annotation() {
    local annotation="$1"
    local source_file="$2"
    local extension="$3"
    local stem="${REPLICATE}.K562.${annotation}.hg38"
    local output_file="$OUTPUT_DIR/${stem}.bed3"
    local source_intervals output_intervals output_bp checksum

    source_intervals="$(awk 'END {print NR + 0}' "$source_file")"
    if [[ "$extension" -eq 0 ]]; then
        awk 'BEGIN {OFS="\t"}
            $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ &&
            $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 > $2 {
                print $1, $2, $3
            }' "$source_file" \
            | "$BEDTOOLS" sort -i - -g "$CHROM_SIZES" \
            | "$BEDTOOLS" merge -i - > "$output_file"
    else
        awk 'BEGIN {OFS="\t"}
            $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ &&
            $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 > $2 {
                print $1, $2, $3
            }' "$source_file" \
            | "$BEDTOOLS" slop -i - -g "$CHROM_SIZES" -b "$extension" \
            | "$BEDTOOLS" sort -i - -g "$CHROM_SIZES" \
            | "$BEDTOOLS" merge -i - > "$output_file"
    fi

    read -r output_intervals output_bp < <(
        awk '{n++; bp += $3 - $2} END {print n + 0, bp + 0}' "$output_file"
    )
    [[ "$output_intervals" -ge 100 ]] || {
        echo "Too few intervals for $annotation: $output_intervals" >&2
        exit 1
    }
    checksum="$(sha256_file "$output_file")"
    printf 'K562\tK562\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$annotation" "$stem" "$source_file" "$source_intervals" \
        "$output_intervals" "$output_bp" "$checksum" >> "$MANIFEST"
}

printf 'cell\tcell_slug\tannotation\tstem\tsource_file\tsource_intervals\toutput_intervals\toutput_bp\tsha256\n' > "$MANIFEST"
prepare_annotation DNase "$DNASE_BED" 0
prepare_annotation ATAC "$ATAC_BED" 0
prepare_annotation DNaseFP10 "$DNASE_FP_BED" 10
prepare_annotation ATACFP10 "$ATAC_FP_BED" 10

[[ "$(awk 'END {print NR}' "$MANIFEST")" -eq 5 ]] || {
    echo "Expected four annotations in $MANIFEST" >&2
    exit 1
}
cat "$MANIFEST"
