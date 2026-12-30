#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 SOURCE_DIR OUTPUT_DIR" >&2
    exit 2
fi

SOURCE_DIR="$(cd "$1" && pwd)"
OUTPUT_DIR="$2"
FP_DIR="$SOURCE_DIR/footprints"
NDR_DIR="$SOURCE_DIR/NDR"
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

emit_bed() {
    local source_file=$1
    local annotation=$2
    local output_file=$3

    case "$annotation" in
        FPraw)
            awk 'BEGIN {OFS="\t"}
                NR > 1 && $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ &&
                $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 > $2 {
                    print $1, $2, $3
                }' "$source_file"
            ;;
        FP50)
            awk 'BEGIN {OFS="\t"}
                NR > 1 && $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ &&
                $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 > $2 {
                    start = $2 - 50
                    if (start < 0) start = 0
                    print $1, start, $3 + 50
                }' "$source_file"
            ;;
        NDRraw)
            awk 'BEGIN {OFS="\t"}
                $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ &&
                $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 > $2 {
                    print $1, $2, $3
                }' "$source_file"
            ;;
        *)
            echo "Unknown annotation: $annotation" >&2
            return 2
            ;;
    esac | bedtools sort -i - | bedtools merge -i - > "$output_file"
}

annotation_count=0
cell_count=0
for footprint_file in "$FP_DIR"/*_NDR_Called_Footprints.bed; do
    cell="$(basename "$footprint_file" _NDR_Called_Footprints.bed)"
    ndr_file="$NDR_DIR/${cell}_NDR.bed"
    if [[ ! -f "$ndr_file" ]]; then
        echo "Missing matched NDR file for $cell: $ndr_file" >&2
        exit 1
    fi

    cell_slug="$(printf '%s' "$cell" | tr -c 'A-Za-z0-9' '_')"
    if [[ "$cell_slug" =~ ^[0-9] ]]; then
        cell_slug="C${cell_slug}"
    fi
    cell_count=$((cell_count + 1))

    for annotation in FPraw FP50 NDRraw; do
        if [[ "$annotation" == NDRraw ]]; then
            source_file="$ndr_file"
        else
            source_file="$footprint_file"
        fi
        stem="FOODIE260818.${cell_slug}.FOODIE.${annotation}.hg38"
        output_file="$OUTPUT_DIR/${stem}.bed3"
        emit_bed "$source_file" "$annotation" "$output_file"

        source_intervals="$(awk 'NR > 1 {n++} END {print n + 0}' "$source_file")"
        read -r output_intervals output_bp < <(
            awk '{n++; bp += $3 - $2} END {print n + 0, bp + 0}' "$output_file"
        )
        if [[ "$output_intervals" -lt 100 ]]; then
            echo "Too few intervals for $stem: $output_intervals" >&2
            exit 1
        fi
        checksum="$(sha256_file "$output_file")"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$cell" "$cell_slug" "$annotation" "$stem" "$source_file" \
            "$source_intervals" "$output_intervals" "$output_bp" "$checksum" \
            >> "$MANIFEST"
        annotation_count=$((annotation_count + 1))
    done
done

if [[ "$cell_count" -ne 21 || "$annotation_count" -ne 63 ]]; then
    echo "Expected 21 cells and 63 annotations; found $cell_count and $annotation_count" >&2
    exit 1
fi

echo "Prepared $annotation_count annotations for $cell_count cells"
echo "Manifest: $MANIFEST"
