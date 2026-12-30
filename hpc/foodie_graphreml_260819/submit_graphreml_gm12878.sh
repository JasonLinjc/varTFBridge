#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:-/__vartfbridge__/ldsc/FOODIE_graphREML_260819}"
GRAPHLD_ROOT="${GRAPHLD_ROOT:-/__vartfbridge__/shared/software/graphld}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-$WORK_ROOT/workflow}"
TRAITS_FILE="$WORKFLOW_ROOT/traits.tsv"
ANNOTATIONS_FILE="$WORKFLOW_ROOT/annotations_gm12878.tsv"
LDGM_POPULATION="${LDGM_POPULATION:-EUR}"
PARTITION="${SLURM_PARTITION:-cpu2}"
CPUS="${SLURM_CPUS:-8}"
MEMORY="${SLURM_MEMORY:-64G}"
TIME_LIMIT="${SLURM_TIME:-24:00:00}"
MAX_CONCURRENT="${MAX_CONCURRENT:-4}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"

for file in "$TRAITS_FILE" "$ANNOTATIONS_FILE" "$WORKFLOW_ROOT/run_graphreml_task.sh" "$WORKFLOW_ROOT/collect_graphreml.py"; do
    [[ -s "$file" ]] || { echo "Missing $file" >&2; exit 1; }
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
done < "$ANNOTATIONS_FILE"

num_traits="$(awk 'END {print NR - 1}' "$TRAITS_FILE")"
num_annotations="$(awk 'END {print NR - 1}' "$ANNOTATIONS_FILE")"
num_tasks=$((num_traits * num_annotations))

array_job="$($SBATCH --parsable \
    --job-name=gr_gm12878 \
    --partition="$PARTITION" \
    --array="0-$((num_tasks - 1))%$MAX_CONCURRENT" \
    --cpus-per-task="$CPUS" \
    --mem="$MEMORY" \
    --time="$TIME_LIMIT" \
    --output="$WORK_ROOT/log/gm_reml.%A_%a.out" \
    --error="$WORK_ROOT/log/gm_reml.%A_%a.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT,GRAPHLD_ROOT=$GRAPHLD_ROOT,LDGM_POPULATION=$LDGM_POPULATION,TRAITS_FILE=$TRAITS_FILE,ANNOTATIONS_FILE=$ANNOTATIONS_FILE" \
    "$WORKFLOW_ROOT/run_graphreml_task.sh")"

collect_output="$WORK_ROOT/collect/GM12878_new_graphreml.tsv"
collect_job="$($SBATCH --parsable \
    --job-name=gr_collect_gm12878 \
    --partition="$PARTITION" \
    --dependency="afterok:$array_job" \
    --cpus-per-task=1 \
    --mem=2G \
    --time=01:00:00 \
    --output="$WORK_ROOT/log/gm_collect.%j.out" \
    --error="$WORK_ROOT/log/gm_collect.%j.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT,ANNOTATIONS_FILE=$ANNOTATIONS_FILE,COLLECT_OUTPUT=$collect_output" \
    --wrap="'$GRAPHLD_ROOT/../Miniconda3/envs/suitesparse/bin/python' '$WORKFLOW_ROOT/collect_graphreml.py'")"

cat > "$WORK_ROOT/submitted_jobs_gm12878.tsv" <<EOF
stage	job_id	tasks	dependency
graphreml	$array_job	$num_tasks
collect	$collect_job	1	$array_job
EOF
cat "$WORK_ROOT/submitted_jobs_gm12878.tsv"
