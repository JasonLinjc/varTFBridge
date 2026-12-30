#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:-/__vartfbridge__/ldsc/FOODIE_graphREML_29traits_260820}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-$WORK_ROOT/workflow}"
GRAPHLD_ROOT="${GRAPHLD_ROOT:-/__vartfbridge__/shared/software/graphld}"
SOURCE_DIR="${SOURCE_DIR:-/__vartfbridge__/ldsc/gwas_munged_29_blood_traits_rmMHC_N408112_20260819}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"
CPUS="${SLURM_CPUS:-8}"
MEMORY="${SLURM_MEMORY:-80G}"
TIME_LIMIT="${SLURM_TIME:-24:00:00}"
MAX_CONCURRENT="${SLURM_MAX_CONCURRENT:-8}"

for file in traits_29.tsv annotations.tsv prepare_sumstats.sh run_graphreml_29_task.sh collect_graphreml_29.py; do
    [[ -s "$WORKFLOW_ROOT/$file" ]] || { echo "Missing $WORKFLOW_ROOT/$file" >&2; exit 1; }
done
[[ "$(awk 'END {print NR - 1}' "$WORKFLOW_ROOT/traits_29.tsv")" -eq 29 ]] || {
    echo "traits_29.tsv must contain exactly 29 traits" >&2
    exit 1
}
mkdir -p "$WORK_ROOT/annotations" "$WORK_ROOT/collect" "$WORK_ROOT/log" "$WORK_ROOT/results" "$WORK_ROOT/sumstats"

while IFS=$'\t' read -r cell annotation bed_source bed_name; do
    [[ "$cell" == cell ]] && continue
    [[ -s "$bed_source" ]] || { echo "Missing BED: $bed_source" >&2; exit 1; }
    annot_dir="$WORK_ROOT/annotations/$annotation"
    mkdir -p "$annot_dir"
    for baseline in "$GRAPHLD_ROOT"/data/annot/baselineLD.*.annot; do
        ln -sfn "$baseline" "$annot_dir/$(basename "$baseline")"
    done
    ln -sfn "$bed_source" "$annot_dir/$bed_name"
done < "$WORKFLOW_ROOT/annotations.tsv"

prep_job="$($SBATCH --parsable \
    --job-name=gr29_prep \
    --partition=cpu1 \
    --array="0-28%8" \
    --cpus-per-task=1 \
    --mem=6G \
    --time=03:00:00 \
    --output="$WORK_ROOT/log/prep.%A_%a.out" \
    --error="$WORK_ROOT/log/prep.%A_%a.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT,WORKFLOW_ROOT=$WORKFLOW_ROOT,TRAITS_FILE=$WORKFLOW_ROOT/traits_29.tsv,SOURCE_DIR=$SOURCE_DIR" \
    "$WORKFLOW_ROOT/prepare_sumstats.sh")"

submit_cell() {
    local cell="$1"
    local partition="$2"
    $SBATCH --parsable \
        --job-name="gr29_${cell,,}" \
        --partition="$partition" \
        --dependency="afterok:$prep_job" \
        --array="0-28%${MAX_CONCURRENT}" \
        --cpus-per-task="$CPUS" \
        --mem="$MEMORY" \
        --time="$TIME_LIMIT" \
        --output="$WORK_ROOT/log/${cell}.%A_%a.out" \
        --error="$WORK_ROOT/log/${cell}.%A_%a.err" \
        --export="ALL,WORK_ROOT=$WORK_ROOT,WORKFLOW_ROOT=$WORKFLOW_ROOT,GRAPHLD_ROOT=$GRAPHLD_ROOT,CELL=$cell" \
        "$WORKFLOW_ROOT/run_graphreml_29_task.sh"
}

k562_job="$(submit_cell K562 cpu1)"
gm12878_job="$(submit_cell GM12878 cpu2)"
collect_job="$($SBATCH --parsable \
    --job-name=gr29_collect \
    --partition=cpu1 \
    --dependency="afterany:$k562_job:$gm12878_job" \
    --cpus-per-task=1 \
    --mem=4G \
    --time=01:00:00 \
    --output="$WORK_ROOT/log/collect.%j.out" \
    --error="$WORK_ROOT/log/collect.%j.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT,WORKFLOW_ROOT=$WORKFLOW_ROOT" \
    --wrap="'$GRAPHLD_ROOT/../Miniconda3/envs/suitesparse/bin/python' '$WORKFLOW_ROOT/collect_graphreml_29.py'")"

cat > "$WORK_ROOT/submission.tsv" <<EOF
stage	job_id	tasks	partition	dependency
prepare	$prep_job	29	cpu1
K562_graphreml	$k562_job	29	cpu1	$prep_job
GM12878_graphreml	$gm12878_job	29	cpu2	$prep_job
collect	$collect_job	1	cpu1	$k562_job:$gm12878_job
EOF
cat "$WORK_ROOT/submission.tsv"
