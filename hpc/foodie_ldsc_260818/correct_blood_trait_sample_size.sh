#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 ]]; then
    echo "Usage: $0 SOURCE_DIR OUTPUT_DIR [N]" >&2
    exit 2
fi

SOURCE_DIR=$1
OUTPUT_DIR=$2
SAMPLE_SIZE=${3:-408112}

[[ -d "$SOURCE_DIR" ]] || {
    echo "Missing source directory: $SOURCE_DIR" >&2
    exit 1
}
[[ "$SOURCE_DIR" != "$OUTPUT_DIR" ]] || {
    echo "Refusing to overwrite the source directory" >&2
    exit 1
}
[[ "$SAMPLE_SIZE" =~ ^[1-9][0-9]*$ ]] || {
    echo "N must be a positive integer: $SAMPLE_SIZE" >&2
    exit 2
}

mkdir -p "$OUTPUT_DIR"
shopt -s nullglob
inputs=("$SOURCE_DIR"/*_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz)
if [[ ${#inputs[@]} -ne 29 ]]; then
    echo "Expected 29 blood-trait files, found ${#inputs[@]}" >&2
    exit 1
fi

manifest="$OUTPUT_DIR/sample_size_manifest.tsv"
printf 'file\toriginal_n\tcorrected_n\trows\n' > "$manifest"

for source_file in "${inputs[@]}"; do
    name=$(basename "$source_file")
    output_file="$OUTPUT_DIR/$name"
    tmp_file="$output_file.tmp.$$"
    meta_file="$output_file.meta.$$"

    gzip -cd "$source_file" \
        | awk -v n="$SAMPLE_SIZE" -v meta="$meta_file" '
            BEGIN {OFS="\t"}
            NR == 1 {print; next}
            NR == 2 {original_n=$5}
            {$5=n; print}
            END {print original_n, NR - 1 > meta}
        ' \
        | gzip -c > "$tmp_file"
    mv "$tmp_file" "$output_file"

    gzip -t "$output_file"
    IFS=$'\t' read -r original_n rows < "$meta_file"
    rm -f "$meta_file"
    [[ -n "$original_n" && "$rows" =~ ^[1-9][0-9]*$ ]] || {
        echo "Metadata validation failed for $output_file" >&2
        exit 1
    }
    printf '%s\t%s\t%s\t%s\n' "$name" "$original_n" "$SAMPLE_SIZE" "$rows" \
        >> "$manifest"
done

cat > "$OUTPUT_DIR/README.txt" <<EOF
Corrected 29-trait EUR_CELL_2020 LDSC panel

The source files encoded N=563085. GWAS Catalog study records for PubMed
32888494 (GCST90002379-GCST90002407) report N=408112 for all 29 traits.
Only the N column was changed; SNP, A1, A2, and Z were preserved.

Source: $SOURCE_DIR
Corrected N: $SAMPLE_SIZE
EOF

echo "Wrote ${#inputs[@]} corrected files to $OUTPUT_DIR"
