#!/usr/bin/env bash
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow}"
REPLICATE="${LDSC_REPLICATE:-FOODIE260818}"
MANIFEST="$RUNS_ROOT/beds/$REPLICATE/manifest.tsv"
RESULTS_DIR="$RUNS_ROOT/results/$REPLICATE"
PARTITION="${SLURM_PARTITION:-cpu1}"
CPUS="${SLURM_CPUS:-4}"
MEMORY="${SLURM_MEMORY:-80G}"
TIME_LIMIT="${SLURM_TIME:-04:00:00}"
MAX_CONCURRENT="${SLURM_MAX_CONCURRENT:-4}"
RUN_TAG="${RUN_TAG:-other20_raw_ndr_resume_$(date +%Y%m%d_%H%M%S)}"
RUN_DIR="$RUNS_ROOT/resume/$REPLICATE/$RUN_TAG"
TASKS_TSV="$RUN_DIR/tasks.tsv"
LOG_DIR="$RUN_DIR/log"
OUTPUT="$RUNS_ROOT/collect/${REPLICATE}_other20_FPraw_NDRraw_20traits_enrichment.tsv"

if ! command -v sbatch >/dev/null 2>&1 && [[ -x /__vartfbridge__/slurm/sbatch ]]; then
    export PATH="/__vartfbridge__/slurm:$PATH"
fi
command -v sbatch >/dev/null || { echo "sbatch is not available" >&2; exit 1; }
[[ -f "$MANIFEST" ]] || { echo "Missing manifest: $MANIFEST" >&2; exit 1; }

mkdir -p "$LOG_DIR" "$(dirname "$OUTPUT")"
python3 "$WORKFLOW_ROOT/build_missing_tasks.py" \
    --manifest "$MANIFEST" \
    --results-dir "$RESULTS_DIR" \
    --output "$TASKS_TSV" \
    --annotations FPraw,NDRraw \
    --exclude-cell K562

task_count="$(( $(wc -l < "$TASKS_TSV") - 1 ))"
if [[ "$task_count" -eq 0 ]]; then
    python3 "$WORKFLOW_ROOT/collect_foodie_ldsc.py" \
        --results-dir "$RESULTS_DIR" \
        --manifest "$MANIFEST" \
        --output "$OUTPUT" \
        --annotations FPraw,NDRraw \
        --exclude-cell K562 \
        --expected-rows 800
    echo "All requested results already exist: $OUTPUT"
    exit 0
fi

export_args="ALL,TASKS_TSV=$TASKS_TSV,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG"
pilot_job="$(
    sbatch --parsable \
        --job-name=fd_other_pilot \
        --partition="$PARTITION" \
        --cpus-per-task="$CPUS" \
        --mem="$MEMORY" \
        --time="$TIME_LIMIT" \
        --array=0 \
        --export="$export_args" \
        --output="$LOG_DIR/pilot.%A_%a.out" \
        --error="$LOG_DIR/pilot.%A_%a.err" \
        "$WORKFLOW_ROOT/run_missing_h2_task.sh"
)"

last_index=$((task_count - 1))
array_job="$(
    sbatch --parsable \
        --job-name=fd_other_rawndr \
        --partition="$PARTITION" \
        --cpus-per-task="$CPUS" \
        --mem="$MEMORY" \
        --time="$TIME_LIMIT" \
        --array="0-${last_index}%${MAX_CONCURRENT}" \
        --dependency="afterok:$pilot_job" \
        --export="$export_args" \
        --output="$LOG_DIR/h2.%A_%a.out" \
        --error="$LOG_DIR/h2.%A_%a.err" \
        "$WORKFLOW_ROOT/run_missing_h2_task.sh"
)"

collect_job="$(
    sbatch --parsable \
        --job-name=fd_other_collect \
        --partition="$PARTITION" \
        --cpus-per-task=1 \
        --mem=4G \
        --time=01:00:00 \
        --dependency="afterok:$array_job" \
        --output="$LOG_DIR/collect.%j.out" \
        --error="$LOG_DIR/collect.%j.err" \
        --wrap="set -eu; python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$RESULTS_DIR' --manifest '$MANIFEST' --output '$OUTPUT' --annotations FPraw,NDRraw --exclude-cell K562 --expected-rows 800"
)"

printf 'stage\tjob_id\ttasks\n' > "$RUN_DIR/submission.tsv"
printf 'pilot\t%s\t1\n' "$pilot_job" >> "$RUN_DIR/submission.tsv"
printf 'h2_array\t%s\t%s\n' "$array_job" "$task_count" \
    >> "$RUN_DIR/submission.tsv"
printf 'collect\t%s\t1\n' "$collect_job" >> "$RUN_DIR/submission.tsv"

echo "Submitted $task_count missing regressions"
echo "pilot=$pilot_job array=$array_job collect=$collect_job"
echo "run_dir=$RUN_DIR"
echo "output=$OUTPUT"
