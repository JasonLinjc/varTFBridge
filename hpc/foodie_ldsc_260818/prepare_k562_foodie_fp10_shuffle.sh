#!/usr/bin/env bash
set -euo pipefail

RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
REPLICATE="${REPLICATE:-K562FOODIESHUFFLE10S20260904}"
SEED="${SHUFFLE_SEED:-20260904}"
CHROM_SIZES="${CHROM_SIZES:-/__vartfbridge__/shared/databases/golden_path_hg38/hg38.chrom.sizes}"
BEDTOOLS="${BEDTOOLS:-/__vartfbridge__/shared/software/bedtools/2.31.0/bedtools}"
SOURCE_STEM="FOODIE260818EXT1020.K562.FOODIE.FP10.hg38"
SOURCE_BED="$RUNS_ROOT/beds/FOODIE260818EXT1020/${SOURCE_STEM}.bed3"
OUTPUT_DIR="$RUNS_ROOT/beds/$REPLICATE"
ANNOTATION="FP10shuffle"
STEM="${REPLICATE}.K562.FOODIE.${ANNOTATION}.hg38"
OUTPUT_BED="$OUTPUT_DIR/${STEM}.bed3"
MANIFEST="$OUTPUT_DIR/manifest.tsv"

[[ -x "$BEDTOOLS" ]] || { echo "Missing bedtools: $BEDTOOLS" >&2; exit 1; }
[[ -s "$CHROM_SIZES" ]] || { echo "Missing chromosome sizes: $CHROM_SIZES" >&2; exit 1; }
[[ -s "$SOURCE_BED" ]] || { echo "Missing source FP10 BED: $SOURCE_BED" >&2; exit 1; }
mkdir -p "$OUTPUT_DIR"

"$BEDTOOLS" shuffle \
    -i "$SOURCE_BED" \
    -g "$CHROM_SIZES" \
    -chrom \
    -noOverlapping \
    -seed "$SEED" \
    | "$BEDTOOLS" sort -i - -g "$CHROM_SIZES" > "$OUTPUT_BED"

read -r source_intervals source_bp < <(
    awk '{n++; bp += $3 - $2} END {print n + 0, bp + 0}' "$SOURCE_BED"
)
read -r output_intervals output_bp < <(
    awk '{n++; bp += $3 - $2} END {print n + 0, bp + 0}' "$OUTPUT_BED"
)
[[ "$output_intervals" -eq "$source_intervals" ]] || {
    echo "Interval count changed: $source_intervals -> $output_intervals" >&2
    exit 1
}
[[ "$output_bp" -eq "$source_bp" ]] || {
    echo "Total interval length changed: $source_bp -> $output_bp" >&2
    exit 1
}

checksum="$(sha256sum "$OUTPUT_BED" | awk '{print $1}')"
printf 'cell\tcell_slug\tannotation\tstem\tsource_file\tsource_intervals\toutput_intervals\toutput_bp\tsha256\n' > "$MANIFEST"
printf 'K562\tK562\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$ANNOTATION" "$STEM" "$SOURCE_BED" "$source_intervals" \
    "$output_intervals" "$output_bp" "$checksum" >> "$MANIFEST"

cat "$MANIFEST"
