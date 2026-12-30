#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
COMMON_WORKFLOW_DIR="${COMMON_WORKFLOW_DIR:-$(cd "$SCRIPT_DIR/../biochemical_finemap_compare_28" && pwd)}"
OUTPUT_ROOT="${OUTPUT_ROOT:-/__vartfbridge__/work/blood_29_finemap_compare_hg38_20260903}"
LOCUS_MANIFEST="${LOCUS_MANIFEST:-$OUTPUT_ROOT/run_metadata/benchmark_loci.tsv}"
PARTITION="${SLURM_PARTITION:-cpu1,cpu2}"
METHOD_CONCURRENT="${METHOD_CONCURRENT:-4}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"
METHOD_DEPENDENCY="${METHOD_DEPENDENCY:-}"
dependency_args=()
if [[ -n "$METHOD_DEPENDENCY" ]]; then
    dependency_args=(--dependency="afterok:$METHOD_DEPENDENCY")
fi

[[ -x "$SBATCH" ]] || { echo "Missing sbatch: $SBATCH" >&2; exit 1; }
[[ -s "$LOCUS_MANIFEST" ]] || { echo "Missing $LOCUS_MANIFEST" >&2; exit 1; }
for helper in run_locus_task.sh collect_compare.py order_locus_inputs.py run_susie.R; do
    [[ -s "$COMMON_WORKFLOW_DIR/$helper" ]] || { echo "Missing $COMMON_WORKFLOW_DIR/$helper" >&2; exit 1; }
done
n_loci=$(awk 'END {print NR - 1}' "$LOCUS_MANIFEST")
[[ "$n_loci" -gt 0 ]] || { echo "No loci in $LOCUS_MANIFEST" >&2; exit 1; }
TASK_RANGE="${TASK_RANGE:-0-$((n_loci - 1))}"
mkdir -p "$OUTPUT_ROOT/log" "$OUTPUT_ROOT/comparison" "$OUTPUT_ROOT/run_metadata" "$OUTPUT_ROOT/no_gctb_results"

method_job=$(
    "$SBATCH" --parsable --job-name=blood29_susie_finemap --partition="$PARTITION" \
        --cpus-per-task=8 --mem=208G --time=2-00:00:00 \
        --array="${TASK_RANGE}%${METHOD_CONCURRENT}" \
        "${dependency_args[@]}" \
        --output="$OUTPUT_ROOT/log/methods.%A_%a.out" \
        --error="$OUTPUT_ROOT/log/methods.%A_%a.err" \
        "$COMMON_WORKFLOW_DIR/run_locus_task.sh" "$LOCUS_MANIFEST" "$OUTPUT_ROOT" "$COMMON_WORKFLOW_DIR"
)

collect_job=$(
    "$SBATCH" --parsable --job-name=blood29_finemap_collect --partition="$PARTITION" \
        --cpus-per-task=2 --mem=48G --time=12:00:00 \
        --dependency="afterany:$method_job" \
        --output="$OUTPUT_ROOT/log/collect.%j.out" \
        --error="$OUTPUT_ROOT/log/collect.%j.err" \
        --wrap="python3 '$COMMON_WORKFLOW_DIR/collect_compare.py' --manifest '$LOCUS_MANIFEST' --output-root '$OUTPUT_ROOT' --gctb-root '$OUTPUT_ROOT/no_gctb_results' --output-dir '$OUTPUT_ROOT/comparison'"
)

submission="$OUTPUT_ROOT/run_metadata/method_submission.$(date +%Y%m%d_%H%M%S).tsv"
{
    printf 'stage\tjob_id\ttasks\tdependency\n'
    printf 'susie_and_finemap\t%s\t%s\t%s\n' "$method_job" "$TASK_RANGE" "$METHOD_DEPENDENCY"
    printf 'collect_comparison\t%s\t1\t%s\n' "$collect_job" "$method_job"
} > "$submission"
echo "methods=$method_job collect=$collect_job"
echo "loci=$n_loci tasks=$TASK_RANGE output_root=$OUTPUT_ROOT"
