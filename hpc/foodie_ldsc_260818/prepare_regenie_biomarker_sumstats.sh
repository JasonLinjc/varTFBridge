#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 TASKS_TSV HM3_COORDINATE_MAP" >&2
    exit 2
fi

TASKS_TSV=$1
HM3_MAP=$2
TASK_INDEX="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"

[[ -s "$TASKS_TSV" ]] || { echo "Missing $TASKS_TSV" >&2; exit 1; }
[[ -s "$HM3_MAP" ]] || { echo "Missing $HM3_MAP" >&2; exit 1; }

task_line=$(awk -F '\t' -v i="$TASK_INDEX" '
    NR > 1 && $1 == i {print; found=1; exit}
    END {if (!found) exit 1}
' "$TASKS_TSV")
IFS=$'\t' read -r task_id trait source_file output_file <<< "$task_line"

[[ -s "$source_file" ]] || { echo "Missing $source_file" >&2; exit 1; }
if [[ -s "$output_file" ]]; then
    gzip -t "$output_file"
    echo "Reusing $output_file"
    exit 0
fi

expected_header=$'trait\tID\tCHROM\tGENPOS\tALLELE0\tALLELE1\tA1FREQ\tINFO\tN\tBETA\tSE\tCHISQ\tLOG10P\tp_regenie\tMAC\tmask'
observed_header=$(head -n 1 "$source_file")
[[ "$observed_header" == "$expected_header" ]] || {
    echo "Unexpected REGENIE header in $source_file" >&2
    printf 'Observed: %s\n' "$observed_header" >&2
    exit 1
}

mkdir -p "$(dirname "$output_file")"
tmp_output="${output_file}.tmp.$$"
trap 'rm -f "$tmp_output"' EXIT

compressor=(gzip -c)
if command -v pigz >/dev/null 2>&1; then
    compressor=(pigz -p "${SLURM_CPUS_PER_TASK:-4}" -c)
fi

awk 'BEGIN {FS=OFS="\t"}
    NR == FNR {
        key = $1 SUBSEP $2
        map_snp[key] = $3
        map_a1[key] = toupper($4)
        map_a2[key] = toupper($5)
        next
    }
    FNR == 1 {
        print "SNP", "A1", "A2", "Z", "N"
        next
    }
    {
        chrom = $3
        sub(/^chr/, "", chrom)
        pos = $4 + 0
        if (chrom !~ /^[0-9]+$/ || chrom < 1 || chrom > 22) next
        if (chrom == 6 && pos >= 25000000 && pos <= 34000000) next
        if (($8 + 0) < 0.9 || ($7 + 0) <= 0.01 || ($7 + 0) >= 0.99) next
        if (($9 + 0) <= 0 || ($11 + 0) == 0) next

        key = chrom SUBSEP pos
        if (!(key in map_snp)) next
        a1 = toupper($6)
        a2 = toupper($5)
        r1 = map_a1[key]
        r2 = map_a2[key]
        if (!((a1 == r1 && a2 == r2) || (a1 == r2 && a2 == r1))) next
        pair = a1 a2
        if (pair == "AT" || pair == "TA" || pair == "CG" || pair == "GC") next
        snp = map_snp[key]
        if (seen[snp]++) next

        z = ($10 + 0) / ($11 + 0)
        printf "%s\t%s\t%s\t%.10g\t%s\n", snp, a1, a2, z, $9
    }
' "$HM3_MAP" "$source_file" | "${compressor[@]}" > "$tmp_output"

gzip -t "$tmp_output"
rows=$(gzip -cd "$tmp_output" | awk 'END {print NR - 1}')
[[ "$rows" -gt 100000 ]] || {
    echo "Too few retained variants for $trait: $rows" >&2
    exit 1
}
mv "$tmp_output" "$output_file"
trap - EXIT
echo "Prepared $trait with $rows HapMap3 variants: $output_file"
