#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:-/__vartfbridge__/ldsc/FOODIE_graphREML_29traits_260820}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-$WORK_ROOT/workflow}"
GRAPHLD_ROOT="${GRAPHLD_ROOT:-/__vartfbridge__/shared/software/graphld}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"
CPUS="${SLURM_CPUS:-8}"
MEMORY="${SLURM_MEMORY:-80G}"
TIME_LIMIT="${SLURM_TIME:-24:00:00}"

[[ -s "$WORKFLOW_ROOT/run_qc_diagnostic_task.sh" ]] || {
    echo "Missing $WORKFLOW_ROOT/run_qc_diagnostic_task.sh" >&2
    exit 1
}
mkdir -p "$WORK_ROOT/qc_results" "$WORK_ROOT/log/qc_diagnostic"

submit_cell() {
    local cell="$1"
    local partition="$2"
    $SBATCH --parsable \
        --job-name="grdiag_${cell,,}" \
        --partition="$partition" \
        --array="0-3%4" \
        --cpus-per-task="$CPUS" \
        --mem="$MEMORY" \
        --time="$TIME_LIMIT" \
        --output="$WORK_ROOT/log/qc_diagnostic/${cell}.%A_%a.out" \
        --error="$WORK_ROOT/log/qc_diagnostic/${cell}.%A_%a.err" \
        --export="ALL,WORK_ROOT=$WORK_ROOT,CELL=$cell,GRAPHLD_ROOT=$GRAPHLD_ROOT" \
        "$WORKFLOW_ROOT/run_qc_diagnostic_task.sh"
}

k562_job="$(submit_cell K562 cpu1)"
gm12878_job="$(submit_cell GM12878 cpu2)"

printf 'stage\tjob_id\ttasks\tpartition\tprofile\n' > "$WORK_ROOT/qc_diagnostic_submission.tsv"
printf 'K562_diagnostic\t%s\t4\tcpu1\txtrace200_iter50_jk50\n' "$k562_job" >> "$WORK_ROOT/qc_diagnostic_submission.tsv"
printf 'GM12878_diagnostic\t%s\t4\tcpu2\txtrace200_iter50_jk50\n' "$gm12878_job" >> "$WORK_ROOT/qc_diagnostic_submission.tsv"
cat "$WORK_ROOT/qc_diagnostic_submission.tsv"
