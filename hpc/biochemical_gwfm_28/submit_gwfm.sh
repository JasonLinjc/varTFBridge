#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
TRAITS_TSV="${TRAITS_TSV:-$SCRIPT_DIR/traits_28.tsv}"
OUTPUT_ROOT="${OUTPUT_ROOT:-/__vartfbridge__/work/biochemical_28_gwfm_hg38_20260902}"
HM3_MAP="${HM3_MAP:-/__vartfbridge__/ldsc/gwas_munged_28_biomarkers_rmMHC_20260901/hm3_hg38_coordinate_alleles.tsv}"
PARTITION="${SLURM_PARTITION:-cpu1,cpu2}"
TASK_RANGE="${TASK_RANGE:-0-27}"
PREP_CONCURRENT="${PREP_CONCURRENT:-8}"
GWFM_CONCURRENT="${GWFM_CONCURRENT:-8}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"

[[ -x "$SBATCH" ]] || { echo "Missing sbatch executable: $SBATCH" >&2; exit 1; }
[[ -s "$TRAITS_TSV" ]] || { echo "Missing $TRAITS_TSV" >&2; exit 1; }
[[ -s "$HM3_MAP" ]] || { echo "Missing $HM3_MAP" >&2; exit 1; }
[[ "$(awk 'END {print NR - 1}' "$TRAITS_TSV")" -eq 28 ]] || {
    echo "Expected exactly 28 traits in $TRAITS_TSV" >&2
    exit 1
}

mkdir -p "$OUTPUT_ROOT/log" "$OUTPUT_ROOT/status" "$OUTPUT_ROOT/run_metadata"
cp "$TRAITS_TSV" "$OUTPUT_ROOT/run_metadata/traits_28.tsv"

prep_job=$(
    "$SBATCH" --parsable --job-name=bio28_gwfm_prep --partition="$PARTITION" \
        --cpus-per-task=4 --mem=24G --time=12:00:00 \
        --array="${TASK_RANGE}%${PREP_CONCURRENT}" \
        --output="$OUTPUT_ROOT/log/prep.%A_%a.out" \
        --error="$OUTPUT_ROOT/log/prep.%A_%a.err" \
        "$SCRIPT_DIR/prepare_gctb_ma.sh" "$TRAITS_TSV" "$HM3_MAP" "$OUTPUT_ROOT"
)

gwfm_job=$(
    "$SBATCH" --parsable --job-name=bio28_gwfm --partition="$PARTITION" \
        --nodes=1 --cpus-per-task=32 --mem=400G --time=3-00:00:00 \
        --array="${TASK_RANGE}%${GWFM_CONCURRENT}" --dependency="afterok:$prep_job" \
        --output="$OUTPUT_ROOT/log/gwfm.%A_%a.out" \
        --error="$OUTPUT_ROOT/log/gwfm.%A_%a.err" \
        "$SCRIPT_DIR/run_gwfm_task.sh" "$TRAITS_TSV" "$OUTPUT_ROOT"
)

status_job=$(
    "$SBATCH" --parsable --job-name=bio28_gwfm_status --partition="$PARTITION" \
        --cpus-per-task=1 --mem=4G --time=01:00:00 --dependency="afterany:$gwfm_job" \
        --output="$OUTPUT_ROOT/log/status.%j.out" \
        --error="$OUTPUT_ROOT/log/status.%j.err" \
        --wrap="python3 '$SCRIPT_DIR/collect_status.py' --traits '$TRAITS_TSV' --output-root '$OUTPUT_ROOT' --output '$OUTPUT_ROOT/run_metadata/status.tsv'"
)

submission_file="$OUTPUT_ROOT/run_metadata/submission.$(date +%Y%m%d_%H%M%S).tsv"
{
    printf 'stage\tjob_id\ttasks\tpartition\tdependency\n'
    printf 'prepare_ma\t%s\t%s\t%s\t\n' "$prep_job" "$TASK_RANGE" "$PARTITION"
    printf 'impute_and_gwfm\t%s\t%s\t%s\t%s\n' "$gwfm_job" "$TASK_RANGE" "$PARTITION" "$prep_job"
    printf 'collect_status\t%s\t1\t%s\t%s\n' "$status_job" "$PARTITION" "$gwfm_job"
} > "$submission_file"

echo "prepare=$prep_job gwfm=$gwfm_job status=$status_job"
echo "tasks=$TASK_RANGE output_root=$OUTPUT_ROOT"
echo "submission=$submission_file"
