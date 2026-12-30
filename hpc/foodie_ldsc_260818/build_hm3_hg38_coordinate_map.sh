#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 LDSC_REF_ROOT OUTPUT_TSV" >&2
    exit 2
fi

REF_ROOT=$1
OUTPUT_TSV=$2
HM3_SNPLIST="$REF_ROOT/w_hm3.snplist"
PLINK_DIR="$REF_ROOT/plink_files_GRCh38"

[[ -s "$HM3_SNPLIST" ]] || { echo "Missing $HM3_SNPLIST" >&2; exit 1; }
for chrom in $(seq 1 22); do
    bim="$PLINK_DIR/1000G.EUR.hg38.${chrom}.bim"
    [[ -s "$bim" ]] || { echo "Missing $bim" >&2; exit 1; }
done

mkdir -p "$(dirname "$OUTPUT_TSV")"
if [[ -s "$OUTPUT_TSV" ]] && [[ "$(wc -l < "$OUTPUT_TSV")" -gt 900000 ]]; then
    echo "Reusing $OUTPUT_TSV"
    exit 0
fi

tmp_output="${OUTPUT_TSV}.tmp.$$"
trap 'rm -f "$tmp_output"' EXIT

awk 'BEGIN {OFS="\t"}
    NR == FNR {
        if (FNR > 1) {
            hm3_a1[$1] = toupper($2)
            hm3_a2[$1] = toupper($3)
        }
        next
    }
    ($2 in hm3_a1) {
        print $1, $4, $2, hm3_a1[$2], hm3_a2[$2]
    }
' "$HM3_SNPLIST" "$PLINK_DIR"/1000G.EUR.hg38.{1..22}.bim > "$tmp_output"

rows=$(wc -l < "$tmp_output")
[[ "$rows" -gt 900000 ]] || {
    echo "Expected more than 900,000 mapped HapMap3 variants, found $rows" >&2
    exit 1
}
mv "$tmp_output" "$OUTPUT_TSV"
trap - EXIT
echo "Wrote $rows HapMap3 coordinate mappings to $OUTPUT_TSV"
