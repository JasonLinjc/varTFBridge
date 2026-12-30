#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
COMMON_WORKFLOW_DIR="${COMMON_WORKFLOW_DIR:-$(cd "$SCRIPT_DIR/../biochemical_finemap_compare_28" && pwd)}"
TRAITS_TSV="${TRAITS_TSV:-$SCRIPT_DIR/traits_29.tsv}"
OUTPUT_ROOT="${OUTPUT_ROOT:-/__vartfbridge__/work/blood_29_finemap_compare_hg38_20260903}"
PARTITION="${SLURM_PARTITION:-cpu1,cpu2}"
TASK_RANGE="${TASK_RANGE:-0-28}"
PREP_CONCURRENT="${PREP_CONCURRENT:-4}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"
if [[ -z "${ALLOW_MISSING_TRAITS:-}" ]]; then
    [[ "$TASK_RANGE" == "0-28" ]] && ALLOW_MISSING_TRAITS=0 || ALLOW_MISSING_TRAITS=1
fi
combine_flag=""
[[ "$ALLOW_MISSING_TRAITS" == "1" ]] && combine_flag="--allow-missing"

[[ -x "$SBATCH" ]] || { echo "Missing sbatch: $SBATCH" >&2; exit 1; }
[[ -s "$TRAITS_TSV" ]] || { echo "Missing $TRAITS_TSV" >&2; exit 1; }
for helper in combine_loci.py select_benchmark_loci.py; do
    [[ -s "$COMMON_WORKFLOW_DIR/$helper" ]] || { echo "Missing $COMMON_WORKFLOW_DIR/$helper" >&2; exit 1; }
done
mkdir -p "$OUTPUT_ROOT/log" "$OUTPUT_ROOT/status" "$OUTPUT_ROOT/run_metadata"
cp "$TRAITS_TSV" "$OUTPUT_ROOT/run_metadata/traits_29.tsv"

prep_job=$(
    "$SBATCH" --parsable --job-name=blood29_locus_prep --partition="$PARTITION" \
        --cpus-per-task=2 --mem=64G --time=12:00:00 \
        --array="${TASK_RANGE}%${PREP_CONCURRENT}" \
        --output="$OUTPUT_ROOT/log/prepare.%A_%a.out" \
        --error="$OUTPUT_ROOT/log/prepare.%A_%a.err" \
        "$SCRIPT_DIR/prepare_trait_task.sh" "$TRAITS_TSV" "$OUTPUT_ROOT" "$SCRIPT_DIR"
)

combine_job=$(
    "$SBATCH" --parsable --job-name=blood29_locus_manifest --partition="$PARTITION" \
        --cpus-per-task=1 --mem=4G --time=01:00:00 \
        --dependency="afterok:$prep_job" \
        --output="$OUTPUT_ROOT/log/manifest.%j.out" \
        --error="$OUTPUT_ROOT/log/manifest.%j.err" \
        --wrap="python3 '$COMMON_WORKFLOW_DIR/combine_loci.py' --traits '$TRAITS_TSV' --output-root '$OUTPUT_ROOT' --output '$OUTPUT_ROOT/run_metadata/loci.tsv' $combine_flag"
)

benchmark_job=$(
    "$SBATCH" --parsable --job-name=blood29_locus_benchmark --partition="$PARTITION" \
        --cpus-per-task=1 --mem=4G --time=01:00:00 \
        --dependency="afterok:$combine_job" \
        --output="$OUTPUT_ROOT/log/benchmark.%j.out" \
        --error="$OUTPUT_ROOT/log/benchmark.%j.err" \
        --wrap="python3 '$COMMON_WORKFLOW_DIR/select_benchmark_loci.py' --manifest '$OUTPUT_ROOT/run_metadata/loci.tsv' --output '$OUTPUT_ROOT/run_metadata/benchmark_loci.tsv' --qc-output '$OUTPUT_ROOT/run_metadata/benchmark_selection_qc.tsv' --top-per-trait 3"
)

controller_job=$(
    "$SBATCH" --parsable --job-name=blood29_submit_methods --partition="$PARTITION" \
        --cpus-per-task=1 --mem=1G --time=00:20:00 \
        --dependency="afterok:$benchmark_job" \
        --output="$OUTPUT_ROOT/log/submit_methods.%j.out" \
        --error="$OUTPUT_ROOT/log/submit_methods.%j.err" \
        --wrap="OUTPUT_ROOT='$OUTPUT_ROOT' COMMON_WORKFLOW_DIR='$COMMON_WORKFLOW_DIR' bash '$SCRIPT_DIR/submit_methods.sh'"
)

submission="$OUTPUT_ROOT/run_metadata/prepare_submission.$(date +%Y%m%d_%H%M%S).tsv"
{
    printf 'stage\tjob_id\ttasks\tdependency\n'
    printf 'prepare_loci\t%s\t%s\t\n' "$prep_job" "$TASK_RANGE"
    printf 'combine_manifest\t%s\t1\t%s\n' "$combine_job" "$prep_job"
    printf 'select_benchmark\t%s\t1\t%s\n' "$benchmark_job" "$combine_job"
    printf 'submit_methods\t%s\t1\t%s\n' "$controller_job" "$benchmark_job"
} > "$submission"
echo "prepare=$prep_job manifest=$combine_job benchmark=$benchmark_job controller=$controller_job"
echo "output_root=$OUTPUT_ROOT submission=$submission"
