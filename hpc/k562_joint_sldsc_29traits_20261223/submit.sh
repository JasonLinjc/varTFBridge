#!/usr/bin/env bash
set -euo pipefail

ROOT=/__vartfbridge__/work/varTFBridge/k562_joint_sldsc_29traits_20261223
SBATCH=/__vartfbridge__/slurm/sbatch
PART="${SLURM_PARTITION:-cpu2}"
mkdir -p "$ROOT/logs"

prep_job=$("$SBATCH" --parsable \
    --job-name=k562_jldsc_prep \
    --partition="$PART" \
    --cpus-per-task=1 \
    --mem=8G \
    --time=00:30:00 \
    --output="$ROOT/logs/prep.%j.out" \
    --error="$ROOT/logs/prep.%j.err" \
    "$ROOT/prep.sbatch" "$ROOT")
prep_job="${prep_job%%;*}"

arr_job=$("$SBATCH" --parsable \
    --job-name=k562_jldsc_h2 \
    --partition="$PART" \
    --dependency="afterok:$prep_job" \
    --array="0-115%40" \
    --cpus-per-task=2 \
    --mem=32G \
    --time=02:00:00 \
    --output="$ROOT/logs/h2.%A_%a.out" \
    --error="$ROOT/logs/h2.%A_%a.err" \
    "$ROOT/h2.sbatch" "$ROOT")
arr_job="${arr_job%%;*}"

col_job=$("$SBATCH" --parsable \
    --job-name=k562_jldsc_col \
    --partition="$PART" \
    --dependency="afterok:$arr_job" \
    --cpus-per-task=1 \
    --mem=4G \
    --time=00:30:00 \
    --output="$ROOT/logs/collect.%j.out" \
    --error="$ROOT/logs/collect.%j.err" \
    "$ROOT/collect.sbatch" "$ROOT")
col_job="${col_job%%;*}"

{
    printf 'stage\tjob_id\tdependency\tpartition\tresources\troot\tsubmitted_utc\n'
    ts=$(date -u +%Y-%m-%dT%H:%M:%SZ)
    printf 'prep\t%s\tnone\t%s\t1cpu/8G/30m\t%s\t%s\n' "$prep_job" "$PART" "$ROOT" "$ts"
    printf 'h2_array_0_115\t%s\tafterok:%s\t%s\t2cpu/32G/2h(%%40)\t%s\t%s\n' "$arr_job" "$prep_job" "$PART" "$ROOT" "$ts"
    printf 'collect\t%s\tafterok:%s\t%s\t1cpu/4G/30m\t%s\t%s\n' "$col_job" "$arr_job" "$PART" "$ROOT" "$ts"
} > "$ROOT/jobs.tsv"

cat "$ROOT/jobs.tsv"
