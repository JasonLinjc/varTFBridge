#!/usr/bin/env bash
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow}"
MUNGED_DIR="${MUNGED_DIR:-/__vartfbridge__/ldsc/gwas_munged_28_biomarkers_rmMHC_20260901}"
TARGET_CELL="${TARGET_CELL:?TARGET_CELL is required}"
CELL_TAG=$(printf '%s' "$TARGET_CELL" | tr '[:upper:]' '[:lower:]')
RUN_TAG="${RUN_TAG:-${CELL_TAG}_biomarker28_$(date +%Y%m%d_%H%M%S)}"
RUN_DIR="$RUNS_ROOT/resume/FOODIE260818_BIOMARKER28/$RUN_TAG"
RESULTS_DIR="$RUNS_ROOT/results/FOODIE260818_${TARGET_CELL}_28biomarkers"
OUTPUT="$RUNS_ROOT/collect/FOODIE260818_${TARGET_CELL}_28biomarkers_enrichment.tsv"
FULL_MANIFEST="$RUNS_ROOT/beds/FOODIE260818/manifest.tsv"
CELL_MANIFEST="$RUN_DIR/manifest.${TARGET_CELL}.FP.tsv"
TASKS_TSV="$RUN_DIR/tasks.${TARGET_CELL}.tsv"
PARTITION="${SLURM_PARTITION:-cpu1}"
CPUS="${SLURM_CPUS:-4}"
MEMORY="${SLURM_MEMORY:-80G}"
TIME_LIMIT="${SLURM_TIME:-06:00:00}"
MAX_CONCURRENT="${SLURM_MAX_CONCURRENT:-14}"

if ! command -v sbatch >/dev/null 2>&1 && [[ -x /__vartfbridge__/slurm/sbatch ]]; then
    export PATH="/__vartfbridge__/slurm:$PATH"
fi
command -v sbatch >/dev/null || { echo "sbatch unavailable" >&2; exit 1; }
[[ -s "$FULL_MANIFEST" ]] || { echo "Missing $FULL_MANIFEST" >&2; exit 1; }
[[ -x "$WORKFLOW_ROOT/run_external_h2_task.sh" ]] || { echo "Missing LDSC task runner" >&2; exit 1; }
mkdir -p "$RUN_DIR/log" "$RESULTS_DIR" "$(dirname "$OUTPUT")"

awk -F '\t' -v cell="$TARGET_CELL" \
    'NR == 1 || ($2 == cell && ($3 == "FPraw" || $3 == "FP50"))' \
    "$FULL_MANIFEST" > "$CELL_MANIFEST"
[[ "$(awk 'END {print NR}' "$CELL_MANIFEST")" -eq 3 ]] || {
    echo "Expected $TARGET_CELL FPraw and FP50 manifest rows" >&2
    exit 1
}

traits=(
    alanine_aminotransferase albumin alkaline_phosphatase apolipoprotein_a
    apolipoprotein_b aspartate_aminotransferase c_reactive_protein calcium
    cholesterol creatinine cystatin_c direct_bilirubin gamma_glutamyltransferase
    glycated_haemoglobin_hba1c high_density_lipoprotein
    low_density_lipoprotein oestradiol_female phosphate rheumatoid_factor shbg
    testosterone_female testosterone_male total_bilirubin total_protein
    triglycerides urate urea vitamin_d
)
[[ "${#traits[@]}" -eq 28 ]] || { echo "Expected 28 traits" >&2; exit 1; }

for trait in "${traits[@]}"; do
    sumstats="$MUNGED_DIR/${trait}.sumstats.gz"
    [[ -s "$sumstats" ]] || { echo "Missing $sumstats" >&2; exit 1; }
    gzip -t "$sumstats"
done

printf 'task_id\tcell\tannotation\tstem\ttrait\tsumstats\texpected_result\n' > "$TASKS_TSV"
task_id=0
while IFS=$'\t' read -r cell cell_slug annotation stem rest; do
    [[ "$cell" == "$TARGET_CELL" ]] || continue
    annot_dir="$RUNS_ROOT/split_annot/$stem"
    for chrom in $(seq 1 22); do
        [[ -s "$annot_dir/${stem}.${chrom}.l2.ldscore.gz" ]] || {
            echo "Missing LD score: $annot_dir/${stem}.${chrom}.l2.ldscore.gz" >&2
            exit 1
        }
    done
    for trait in "${traits[@]}"; do
        sumstats="$MUNGED_DIR/${trait}.sumstats.gz"
        expected="$RESULTS_DIR/${trait}_baseline_plus_${stem}_ldsc.results"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$task_id" "$cell" "$annotation" "$stem" "$trait" "$sumstats" "$expected" >> "$TASKS_TSV"
        task_id=$((task_id + 1))
    done
done < <(tail -n +2 "$CELL_MANIFEST")
[[ "$task_id" -eq 56 ]] || { echo "Expected 56 LDSC tasks, found $task_id" >&2; exit 1; }

export_common="WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RESULTS_DIR=$RESULTS_DIR"
h2_job=$(sbatch --parsable --job-name="fd_${CELL_TAG}_bio28" --partition="$PARTITION" \
    --cpus-per-task="$CPUS" --mem="$MEMORY" --time="$TIME_LIMIT" \
    --array="0-55%${MAX_CONCURRENT}" \
    --export="ALL,$export_common,TASKS_TSV=$TASKS_TSV" \
    --output="$RUN_DIR/log/h2.%A_%a.out" --error="$RUN_DIR/log/h2.%A_%a.err" \
    "$WORKFLOW_ROOT/run_external_h2_task.sh")

collect_job=$(sbatch --parsable --job-name="fd_${CELL_TAG}_bio28_collect" --partition="$PARTITION" \
    --cpus-per-task=1 --mem=4G --time=01:00:00 --dependency="afterok:$h2_job" \
    --output="$RUN_DIR/log/collect.%j.out" --error="$RUN_DIR/log/collect.%j.err" \
    --wrap="set -eu; python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$RESULTS_DIR' --manifest '$CELL_MANIFEST' --output '$OUTPUT' --expected-rows 56")

{
    printf 'stage\tjob_id\ttasks\tpartition\n'
    printf '%s_biomarker_h2\t%s\t56\t%s\n' "$TARGET_CELL" "$h2_job" "$PARTITION"
    printf 'collect\t%s\t1\t%s\n' "$collect_job" "$PARTITION"
} > "$RUN_DIR/submission.tsv"

echo "${TARGET_CELL}_biomarker_h2=$h2_job collect=$collect_job"
echo "run_dir=$RUN_DIR"
echo "output=$OUTPUT"
