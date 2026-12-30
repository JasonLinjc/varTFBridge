#!/usr/bin/env bash
set -euo pipefail

RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
SOURCE_REPLICATE="${SOURCE_REPLICATE:-FOODIE260818}"
TARGET_REPLICATE="${TARGET_REPLICATE:-FOODIE260818EXT1020}"
CHROM_SIZES="${CHROM_SIZES:-/__vartfbridge__/shared/databases/golden_path_hg38/hg38.chrom.sizes}"
BEDTOOLS="${BEDTOOLS:-/__vartfbridge__/shared/software/bedtools/2.31.0/bedtools}"
SOURCE_DIR="$RUNS_ROOT/beds/$SOURCE_REPLICATE"
OUTPUT_DIR="$RUNS_ROOT/beds/$TARGET_REPLICATE"
MANIFEST="$OUTPUT_DIR/manifest.tsv"

[[ -x "$BEDTOOLS" ]] || { echo "Missing bedtools: $BEDTOOLS" >&2; exit 1; }
[[ -s "$CHROM_SIZES" ]] || { echo "Missing chromosome sizes: $CHROM_SIZES" >&2; exit 1; }
mkdir -p "$OUTPUT_DIR"

sha256_file() {
    if command -v sha256sum >/dev/null 2>&1; then
        sha256sum "$1" | awk '{print $1}'
    else
        shasum -a 256 "$1" | awk '{print $1}'
    fi
}

printf 'cell\tcell_slug\tannotation\tstem\tsource_file\tsource_intervals\toutput_intervals\toutput_bp\tsha256\n' > "$MANIFEST"

for cell in K562 GM12878; do
    source_stem="FOODIE260818.${cell}.FOODIE.FPraw.hg38"
    source_file="$SOURCE_DIR/${source_stem}.bed3"
    [[ -s "$source_file" ]] || { echo "Missing source BED: $source_file" >&2; exit 1; }
    source_intervals="$(awk 'END {print NR + 0}' "$source_file")"

    for extension in 10 20; do
        annotation="FP${extension}"
        stem="${TARGET_REPLICATE}.${cell}.FOODIE.${annotation}.hg38"
        output_file="$OUTPUT_DIR/${stem}.bed3"
        "$BEDTOOLS" slop -i "$source_file" -g "$CHROM_SIZES" -b "$extension" \
            | "$BEDTOOLS" sort -i - -g "$CHROM_SIZES" \
            | "$BEDTOOLS" merge -i - > "$output_file"

        read -r output_intervals output_bp < <(
            awk '{n++; bp += $3 - $2} END {print n + 0, bp + 0}' "$output_file"
        )
        [[ "$output_intervals" -ge 100 ]] || { echo "Too few intervals: $stem" >&2; exit 1; }
        checksum="$(sha256_file "$output_file")"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$cell" "$cell" "$annotation" "$stem" "$source_file" \
            "$source_intervals" "$output_intervals" "$output_bp" "$checksum" \
            >> "$MANIFEST"
    done
done

[[ "$(awk 'END {print NR}' "$MANIFEST")" -eq 5 ]] || {
    echo "Expected four annotation rows in $MANIFEST" >&2
    exit 1
}
cat "$MANIFEST"
