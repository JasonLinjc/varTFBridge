#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 OLD_K562_BED OUTPUT_DIR" >&2
    exit 2
fi

SOURCE_FILE="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
OUTPUT_DIR="$2"
MANIFEST="$OUTPUT_DIR/manifest.tsv"

command -v bedtools >/dev/null
mkdir -p "$OUTPUT_DIR"
printf 'cell\tcell_slug\tannotation\tstem\tsource_file\tsource_intervals\toutput_intervals\toutput_bp\tsha256\n' > "$MANIFEST"

sha256_file() {
    if command -v sha256sum >/dev/null 2>&1; then
        sha256sum "$1" | awk '{print $1}'
    else
        shasum -a 256 "$1" | awk '{print $1}'
    fi
}

source_intervals="$(awk '$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 > $2 {n++} END {print n + 0}' "$SOURCE_FILE")"

for annotation in FPraw FP50; do
    stem="FOODIEOLDK562.K562.FOODIE.${annotation}.hg38"
    output_file="$OUTPUT_DIR/${stem}.bed3"
    if [[ "$annotation" == FPraw ]]; then
        awk 'BEGIN {OFS="\t"}
            $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ &&
            $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 > $2 {
                print $1, $2, $3
            }' "$SOURCE_FILE"
    else
        awk 'BEGIN {OFS="\t"}
            $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ &&
            $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 > $2 {
                start = $2 - 50
                if (start < 0) start = 0
                print $1, start, $3 + 50
            }' "$SOURCE_FILE"
    fi | bedtools sort -i - | bedtools merge -i - > "$output_file"

    read -r output_intervals output_bp < <(
        awk '{n++; bp += $3 - $2} END {print n + 0, bp + 0}' "$output_file"
    )
    checksum="$(sha256_file "$output_file")"
    printf 'K562\tK562\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$annotation" "$stem" "$SOURCE_FILE" "$source_intervals" \
        "$output_intervals" "$output_bp" "$checksum" >> "$MANIFEST"
done

echo "Prepared old K562 FPraw and FP50 annotations"
echo "Manifest: $MANIFEST"
