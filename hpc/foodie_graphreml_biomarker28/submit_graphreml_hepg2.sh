#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:-/__vartfbridge__/ldsc/FOODIE_graphREML_HepG2_biomarker28_260901}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-$WORK_ROOT/workflow}"
GRAPHLD_ROOT="${GRAPHLD_ROOT:-/__vartfbridge__/shared/software/graphld}"
SOURCE_DIR="${SOURCE_DIR:-/__vartfbridge__/ldsc/gwas_munged_28_biomarkers_rmMHC_20260901}"
LDSC_RESULTS_DIR="${LDSC_RESULTS_DIR:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc/results/FOODIE260818_HepG2_28biomarkers}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"
PARTITION="${SLURM_PARTITION:-cpu1}"
CPUS="${SLURM_CPUS:-8}"
MEMORY="${SLURM_MEMORY:-80G}"
TIME_LIMIT="${SLURM_TIME:-24:00:00}"
MAX_CONCURRENT="${SLURM_MAX_CONCURRENT:-8}"

for file in traits_28.tsv annotations_hepg2.tsv prepare_sumstats.sh run_graphreml_task.sh collect_graphreml.py; do
    [[ -s "$WORKFLOW_ROOT/$file" ]] || { echo "Missing $WORKFLOW_ROOT/$file" >&2; exit 1; }
done
[[ "$(awk 'END {print NR - 1}' "$WORKFLOW_ROOT/traits_28.tsv")" -eq 28 ]] || {
    echo "traits_28.tsv must contain exactly 28 traits" >&2
    exit 1
}
mkdir -p "$WORK_ROOT/annotations" "$WORK_ROOT/collect" "$WORK_ROOT/log" \
    "$WORK_ROOT/results" "$WORK_ROOT/sumstats" "$WORK_ROOT/trait_meta"

while IFS=$'\t' read -r cell annotation bed_source bed_name; do
    [[ "$cell" == cell ]] && continue
    [[ -s "$bed_source" ]] || { echo "Missing BED: $bed_source" >&2; exit 1; }
    annot_dir="$WORK_ROOT/annotations/$annotation"
    mkdir -p "$annot_dir"
    for baseline in "$GRAPHLD_ROOT"/data/annot/baselineLD.*.annot; do
        ln -sfn "$baseline" "$annot_dir/$(basename "$baseline")"
    done
    ln -sfn "$bed_source" "$annot_dir/$bed_name"
done < "$WORKFLOW_ROOT/annotations_hepg2.tsv"

prep_job="$($SBATCH --parsable \
    --job-name=gr_hg2_bio28_prep \
    --partition="$PARTITION" \
    --array="0-27%8" \
    --cpus-per-task=1 \
    --mem=6G \
    --time=03:00:00 \
    --output="$WORK_ROOT/log/prep.%A_%a.out" \
    --error="$WORK_ROOT/log/prep.%A_%a.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT,WORKFLOW_ROOT=$WORKFLOW_ROOT,SOURCE_DIR=$SOURCE_DIR,LDSC_RESULTS_DIR=$LDSC_RESULTS_DIR" \
    "$WORKFLOW_ROOT/prepare_sumstats.sh")"

graphreml_job="$($SBATCH --parsable \
    --job-name=gr_hg2_bio28 \
    --partition="$PARTITION" \
    --dependency="afterok:$prep_job" \
    --array="0-27%${MAX_CONCURRENT}" \
    --cpus-per-task="$CPUS" \
    --mem="$MEMORY" \
    --time="$TIME_LIMIT" \
    --output="$WORK_ROOT/log/graphreml.%A_%a.out" \
    --error="$WORK_ROOT/log/graphreml.%A_%a.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT,WORKFLOW_ROOT=$WORKFLOW_ROOT,GRAPHLD_ROOT=$GRAPHLD_ROOT" \
    "$WORKFLOW_ROOT/run_graphreml_task.sh")"

collect_job="$($SBATCH --parsable \
    --job-name=gr_hg2_bio28_collect \
    --partition="$PARTITION" \
    --dependency="afterany:$graphreml_job" \
    --cpus-per-task=1 \
    --mem=4G \
    --time=01:00:00 \
    --output="$WORK_ROOT/log/collect.%j.out" \
    --error="$WORK_ROOT/log/collect.%j.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT,WORKFLOW_ROOT=$WORKFLOW_ROOT" \
    --wrap="'$GRAPHLD_ROOT/../Miniconda3/envs/suitesparse/bin/python' '$WORKFLOW_ROOT/collect_graphreml.py'")"

cat > "$WORK_ROOT/submission.tsv" <<EOF
stage	job_id	tasks	partition	dependency
prepare	$prep_job	28	$PARTITION
HepG2_graphreml	$graphreml_job	28	$PARTITION	$prep_job
collect	$collect_job	1	$PARTITION	$graphreml_job
EOF
cat "$WORK_ROOT/submission.tsv"
