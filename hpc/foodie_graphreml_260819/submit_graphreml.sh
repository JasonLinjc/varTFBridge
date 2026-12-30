#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:-/__vartfbridge__/ldsc/FOODIE_graphREML_260819}"
GRAPHLD_ROOT="${GRAPHLD_ROOT:-/__vartfbridge__/shared/software/graphld}"
LDGM_POPULATION="${LDGM_POPULATION:-EUR}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-$WORK_ROOT/workflow}"
PARTITION="${SLURM_PARTITION:-cpu1}"
CPUS="${SLURM_CPUS:-8}"
MEMORY="${SLURM_MEMORY:-64G}"
TIME_LIMIT="${SLURM_TIME:-24:00:00}"
MAX_CONCURRENT="${MAX_CONCURRENT:-4}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"

for file in traits.tsv annotations.tsv prepare_sumstats.sh run_graphreml_task.sh collect_graphreml.py; do
    [[ -s "$WORKFLOW_ROOT/$file" ]] || { echo "Missing $WORKFLOW_ROOT/$file" >&2; exit 1; }
done
mkdir -p "$WORK_ROOT/annotations" "$WORK_ROOT/log" "$WORK_ROOT/results" "$WORK_ROOT/collect"

while IFS=$'\t' read -r annotation cohort kind bed_source bed_name; do
    [[ "$annotation" == annotation ]] && continue
    [[ -s "$bed_source" ]] || { echo "Missing BED: $bed_source" >&2; exit 1; }
    annot_dir="$WORK_ROOT/annotations/$annotation"
    mkdir -p "$annot_dir"
    for baseline in "$GRAPHLD_ROOT"/data/annot/baselineLD.*.annot; do
        ln -sfn "$baseline" "$annot_dir/$(basename "$baseline")"
    done
    ln -sfn "$bed_source" "$annot_dir/$bed_name"
done < "$WORKFLOW_ROOT/annotations.tsv"

num_traits="$(awk 'END {print NR - 1}' "$WORKFLOW_ROOT/traits.tsv")"
num_annotations="$(awk 'END {print NR - 1}' "$WORKFLOW_ROOT/annotations.tsv")"
num_tasks=$((num_traits * num_annotations))

prep_job="$($SBATCH --parsable \
    --job-name=gr_prep_blood20 \
    --partition="$PARTITION" \
    --array="0-$((num_traits - 1))%4" \
    --cpus-per-task=1 \
    --mem=4G \
    --time=02:00:00 \
    --output="$WORK_ROOT/log/prep.%A_%a.out" \
    --error="$WORK_ROOT/log/prep.%A_%a.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT,TRAITS_FILE=$WORKFLOW_ROOT/traits.tsv" \
    "$WORKFLOW_ROOT/prepare_sumstats.sh")"

pilot_job="$($SBATCH --parsable \
    --job-name=gr_pilot_rbc_newfpraw \
    --partition="$PARTITION" \
    --dependency="afterok:${prep_job}_0" \
    --cpus-per-task="$CPUS" \
    --mem="$MEMORY" \
    --time="$TIME_LIMIT" \
    --output="$WORK_ROOT/log/pilot.%j.out" \
    --error="$WORK_ROOT/log/pilot.%j.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT,GRAPHLD_ROOT=$GRAPHLD_ROOT,LDGM_POPULATION=$LDGM_POPULATION,TRAITS_FILE=$WORKFLOW_ROOT/traits.tsv,ANNOTATIONS_FILE=$WORKFLOW_ROOT/annotations.tsv" \
    "$WORKFLOW_ROOT/run_graphreml_task.sh" 0)"

array_job="$($SBATCH --parsable \
    --job-name=gr_k562_new_old \
    --partition="$PARTITION" \
    --dependency="afterok:$prep_job:$pilot_job" \
    --array="0-$((num_tasks - 1))%$MAX_CONCURRENT" \
    --cpus-per-task="$CPUS" \
    --mem="$MEMORY" \
    --time="$TIME_LIMIT" \
    --output="$WORK_ROOT/log/reml.%A_%a.out" \
    --error="$WORK_ROOT/log/reml.%A_%a.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT,GRAPHLD_ROOT=$GRAPHLD_ROOT,LDGM_POPULATION=$LDGM_POPULATION,TRAITS_FILE=$WORKFLOW_ROOT/traits.tsv,ANNOTATIONS_FILE=$WORKFLOW_ROOT/annotations.tsv" \
    "$WORKFLOW_ROOT/run_graphreml_task.sh")"

collect_job="$($SBATCH --parsable \
    --job-name=gr_collect_k562 \
    --partition="$PARTITION" \
    --dependency="afterok:$array_job" \
    --cpus-per-task=1 \
    --mem=2G \
    --time=01:00:00 \
    --output="$WORK_ROOT/log/collect.%j.out" \
    --error="$WORK_ROOT/log/collect.%j.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT" \
    --wrap="'$GRAPHLD_ROOT/../Miniconda3/envs/suitesparse/bin/python' '$WORKFLOW_ROOT/collect_graphreml.py'")"

cat > "$WORK_ROOT/submitted_jobs.tsv" <<EOF
stage	job_id	tasks	dependency
prepare	$prep_job	$num_traits
pilot	$pilot_job	1	${prep_job}_0
graphreml	$array_job	$num_tasks	$prep_job:$pilot_job
collect	$collect_job	1	$array_job
EOF
cat "$WORK_ROOT/submitted_jobs.tsv"
