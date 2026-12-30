#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:-/__vartfbridge__/ldsc/FOODIE_graphREML_29traits_260820}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-$WORK_ROOT/workflow}"
GRAPHLD_ROOT="${GRAPHLD_ROOT:-/__vartfbridge__/shared/software/graphld}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"
CPUS="${SLURM_CPUS:-8}"
MEMORY="${SLURM_MEMORY:-80G}"
TIME_LIMIT="${SLURM_TIME:-48:00:00}"
K562_DEPENDENCY="${K562_DEPENDENCY:?Set the appropriate prerequisite job ID}"
GM12878_DEPENDENCY="${GM12878_DEPENDENCY:?Set the appropriate prerequisite job ID}"

for file in run_qc_sensitivity_task.sh collect_qc_sensitivity.py; do
    [[ -s "$WORKFLOW_ROOT/$file" ]] || { echo "Missing $WORKFLOW_ROOT/$file" >&2; exit 1; }
done
mkdir -p "$WORK_ROOT/qc_results" "$WORK_ROOT/log/qc" "$WORK_ROOT/collect"

submit_cell() {
    local cell="$1"
    local partition="$2"
    local dependency="$3"
    $SBATCH --parsable \
        --job-name="grqc_${cell,,}" \
        --partition="$partition" \
        --dependency="afterany:$dependency" \
        --array="0-3%2" \
        --cpus-per-task="$CPUS" \
        --mem="$MEMORY" \
        --time="$TIME_LIMIT" \
        --output="$WORK_ROOT/log/qc/${cell}.%A_%a.out" \
        --error="$WORK_ROOT/log/qc/${cell}.%A_%a.err" \
        --export="ALL,WORK_ROOT=$WORK_ROOT,CELL=$cell,GRAPHLD_ROOT=$GRAPHLD_ROOT" \
        "$WORKFLOW_ROOT/run_qc_sensitivity_task.sh"
}

k562_job="$(submit_cell K562 cpu1 "$K562_DEPENDENCY")"
gm12878_job="$(submit_cell GM12878 cpu2 "$GM12878_DEPENDENCY")"
collect_job="$($SBATCH --parsable \
    --job-name=grqc_collect \
    --partition=cpu1 \
    --dependency="afterany:$k562_job:$gm12878_job" \
    --cpus-per-task=1 \
    --mem=4G \
    --time=01:00:00 \
    --output="$WORK_ROOT/log/qc/collect.%j.out" \
    --error="$WORK_ROOT/log/qc/collect.%j.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT" \
    --wrap="'$GRAPHLD_ROOT/../Miniconda3/envs/suitesparse/bin/python' '$WORKFLOW_ROOT/collect_qc_sensitivity.py'")"

cat > "$WORK_ROOT/qc_submission.tsv" <<EOF
stage	job_id	tasks	partition	dependency
K562_qc	$k562_job	4	cpu1	$K562_DEPENDENCY
GM12878_qc	$gm12878_job	4	cpu2	$GM12878_DEPENDENCY
collect_qc	$collect_job	1	cpu1	$k562_job:$gm12878_job
EOF
cat "$WORK_ROOT/qc_submission.tsv"
