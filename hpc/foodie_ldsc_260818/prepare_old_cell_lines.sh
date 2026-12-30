#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 OLD_FOOTPRINT_DIR OUTPUT_ROOT" >&2
    exit 2
fi

SOURCE_DIR="$(cd "$1" && pwd)"
OUTPUT_ROOT="$2"
MANIFEST="$OUTPUT_ROOT/manifest.tsv"

command -v bedtools >/dev/null
mkdir -p "$OUTPUT_ROOT"
printf 'cell\tcell_slug\tannotation\tstem\tsource_file\tsource_intervals\toutput_intervals\toutput_bp\tsha256\n' > "$MANIFEST"

sha256_file() {
    if command -v sha256sum >/dev/null 2>&1; then
        sha256sum "$1" | awk '{print $1}'
    else
        shasum -a 256 "$1" | awk '{print $1}'
    fi
}

for cell in K562 GM12878; do
    source_file="$SOURCE_DIR/${cell}.merged.hg38.bed"
    [[ -s "$source_file" ]] || { echo "Missing $source_file" >&2; exit 1; }
    if [[ "$cell" == K562 ]]; then
        replicate=FOODIEOLDK562
    else
        replicate=FOODIEOLDGM12878
    fi
    output_dir="$OUTPUT_ROOT/$replicate"
    mkdir -p "$output_dir"
    source_intervals="$(awk '$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 > $2 {n++} END {print n + 0}' "$source_file")"

    for annotation in FPraw FP50; do
        stem="${replicate}.${cell}.FOODIE.${annotation}.hg38"
        output_file="$output_dir/${stem}.bed3"
        if [[ "$annotation" == FPraw ]]; then
            awk 'BEGIN {OFS="\t"}
                $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ &&
                $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 > $2 {
                    print $1, $2, $3
                }' "$source_file"
        else
            awk 'BEGIN {OFS="\t"}
                $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ &&
                $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 > $2 {
                    start = $2 - 50
                    if (start < 0) start = 0
                    print $1, start, $3 + 50
                }' "$source_file"
        fi | bedtools sort -i - | bedtools merge -i - > "$output_file"

        read -r output_intervals output_bp < <(
            awk '{n++; bp += $3 - $2} END {print n + 0, bp + 0}' "$output_file"
        )
        checksum="$(sha256_file "$output_file")"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$cell" "$cell" "$annotation" "$stem" "$source_file" \
            "$source_intervals" "$output_intervals" "$output_bp" "$checksum" \
            >> "$MANIFEST"
    done
done

echo "Prepared four old FOODIE annotations"
echo "Manifest: $MANIFEST"
