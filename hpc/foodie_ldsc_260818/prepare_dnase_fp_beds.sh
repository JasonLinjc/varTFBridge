#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 K562_DNASE_FP_BED GM12878_DNASE_FP_BED OUTPUT_DIR" >&2
    exit 2
fi

K562_SOURCE="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
GM12878_SOURCE="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"
OUTPUT_DIR="$3"
MANIFEST="$OUTPUT_DIR/manifest.tsv"

command -v bedtools >/dev/null
mkdir -p "$OUTPUT_DIR"

sha256_file() {
    if command -v sha256sum >/dev/null 2>&1; then
        sha256sum "$1" | awk '{print $1}'
    else
        shasum -a 256 "$1" | awk '{print $1}'
    fi
}

printf 'cell\tcell_slug\tannotation\tstem\tsource_file\tsource_intervals\toutput_intervals\toutput_bp\tsha256\n' > "$MANIFEST"

for item in "K562|ENCFF771QAQ|$K562_SOURCE" "GM12878|ENCFF219AYP|$GM12878_SOURCE"; do
    IFS='|' read -r cell accession source_file <<< "$item"
    [[ -s "$source_file" ]] || { echo "Missing source BED: $source_file" >&2; exit 1; }
    stem="DNASEFP29.${cell}.DNaseFP.${accession}.hg38"
    output_file="$OUTPUT_DIR/${stem}.bed3"

    awk 'BEGIN {OFS="\t"}
        $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ &&
        $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 > $2 {
            print $1, $2, $3
        }' "$source_file" \
        | bedtools sort -i - \
        | bedtools merge -i - \
        > "$output_file"

    source_intervals="$(awk 'END {print NR + 0}' "$source_file")"
    read -r output_intervals output_bp < <(
        awk '{n++; bp += $3 - $2} END {print n + 0, bp + 0}' "$output_file"
    )
    [[ "$output_intervals" -ge 100 ]] || {
        echo "Too few intervals for $stem: $output_intervals" >&2
        exit 1
    }
    checksum="$(sha256_file "$output_file")"
    printf '%s\t%s\tDNaseFP\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$cell" "$cell" "$stem" "$source_file" "$source_intervals" \
        "$output_intervals" "$output_bp" "$checksum" >> "$MANIFEST"
done

echo "Prepared two hg38 DNase-footprint annotations"
echo "Manifest: $MANIFEST"
