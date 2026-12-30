#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OUTPUT_ROOT="${OUTPUT_ROOT:-/__vartfbridge__/work/biochemical_28_finemap_compare_hg38_20260902}"
GCTB_ROOT="${GCTB_ROOT:-/__vartfbridge__/work/biochemical_28_gwfm_hg38_20260902}"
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
n_loci=$(awk 'END {print NR - 1}' "$LOCUS_MANIFEST")
[[ "$n_loci" -gt 0 ]] || { echo "No loci in $LOCUS_MANIFEST" >&2; exit 1; }
TASK_RANGE="${TASK_RANGE:-0-$((n_loci - 1))}"
mkdir -p "$OUTPUT_ROOT/log" "$OUTPUT_ROOT/comparison" "$OUTPUT_ROOT/run_metadata"

method_job=$(
    "$SBATCH" --parsable --job-name=bio28_susie_finemap --partition="$PARTITION" \
        --cpus-per-task=8 --mem=208G --time=2-00:00:00 \
        --array="${TASK_RANGE}%${METHOD_CONCURRENT}" \
        "${dependency_args[@]}" \
        --output="$OUTPUT_ROOT/log/methods.%A_%a.out" \
        --error="$OUTPUT_ROOT/log/methods.%A_%a.err" \
        "$SCRIPT_DIR/run_locus_task.sh" "$LOCUS_MANIFEST" "$OUTPUT_ROOT" "$SCRIPT_DIR"
)

collect_job=$(
    "$SBATCH" --parsable --job-name=bio28_finemap_collect --partition="$PARTITION" \
        --cpus-per-task=2 --mem=48G --time=12:00:00 \
        --dependency="afterany:$method_job" \
        --output="$OUTPUT_ROOT/log/collect.%j.out" \
        --error="$OUTPUT_ROOT/log/collect.%j.err" \
        --wrap="python3 '$SCRIPT_DIR/collect_compare.py' --manifest '$LOCUS_MANIFEST' --output-root '$OUTPUT_ROOT' --gctb-root '$GCTB_ROOT' --output-dir '$OUTPUT_ROOT/comparison'"
)

submission="$OUTPUT_ROOT/run_metadata/method_submission.$(date +%Y%m%d_%H%M%S).tsv"
{
    printf 'stage\tjob_id\ttasks\tdependency\n'
    printf 'susie_and_finemap\t%s\t%s\t\n' "$method_job" "$TASK_RANGE"
    printf 'collect_comparison\t%s\t1\t%s\n' "$collect_job" "$method_job"
} > "$submission"
echo "methods=$method_job collect=$collect_job"
echo "loci=$n_loci tasks=$TASK_RANGE output_root=$OUTPUT_ROOT"
