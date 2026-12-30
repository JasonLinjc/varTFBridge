#!/usr/bin/env bash
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow}"
SUMSTATS_DIR="${SUMSTATS_DIR:-/__vartfbridge__/ldsc/gwas_munged_29_blood_traits_rmMHC_N408112_20260819}"
TARGET_CELL="${TARGET_CELL:-GM12878}"
CELL_TAG="$(printf '%s' "$TARGET_CELL" | tr '[:upper:]' '[:lower:]')"
RUN_TAG="${RUN_TAG:-${CELL_TAG}_new_29_$(date +%Y%m%d_%H%M%S)}"
RUN_DIR="$RUNS_ROOT/resume/FOODIE260818_29/$RUN_TAG"
RESULTS_DIR="$RUNS_ROOT/results/FOODIE260818_${TARGET_CELL}_29traits_N408112"
OUTPUT="$RUNS_ROOT/collect/FOODIE260818_${TARGET_CELL}_29traits_N408112_enrichment.tsv"
FULL_MANIFEST="$RUNS_ROOT/beds/FOODIE260818/manifest.tsv"
GM_MANIFEST="$RUN_DIR/manifest.${TARGET_CELL}.FP.tsv"
TASKS_TSV="$RUN_DIR/tasks.${TARGET_CELL}.tsv"
PARTITION="${SLURM_PARTITION:-cpu2}"
CPUS="${SLURM_CPUS:-4}"
MEMORY="${SLURM_MEMORY:-80G}"
TIME_LIMIT="${SLURM_TIME:-06:00:00}"
MAX_CONCURRENT="${SLURM_MAX_CONCURRENT:-29}"

if ! command -v sbatch >/dev/null 2>&1 && [[ -x /__vartfbridge__/slurm/sbatch ]]; then
    export PATH="/__vartfbridge__/slurm:$PATH"
fi
command -v sbatch >/dev/null || { echo "sbatch unavailable" >&2; exit 1; }
[[ -s "$FULL_MANIFEST" ]] || { echo "Missing manifest: $FULL_MANIFEST" >&2; exit 1; }
[[ -x "$WORKFLOW_ROOT/run_external_h2_task.sh" ]] || { echo "Missing task runner" >&2; exit 1; }
mkdir -p "$RUN_DIR/log" "$RESULTS_DIR" "$(dirname "$OUTPUT")"

awk -F '\t' -v cell="$TARGET_CELL" 'NR == 1 || ($2 == cell && ($3 == "FPraw" || $3 == "FP50"))' \
    "$FULL_MANIFEST" > "$GM_MANIFEST"
[[ "$(awk 'END {print NR}' "$GM_MANIFEST")" -eq 3 ]] || {
    echo "Expected $TARGET_CELL FPraw and FP50 manifest rows" >&2
    exit 1
}

trait_map=(
    baso:baso baso_p:baso_p eo:eo eo_p:eo_p hct:hct hgb:hgb
    hlr:hlr hlr_p:hlr_p irf:irf lymph:lym lymph_p:lym_p mch:mch
    mchc:mchc mcv:mcv mono:mono mono_p:mono_p mpv:mpv mrv:mrv
    mscv:mscv neut:neut neut_p:neut_p pct:pct pdw:pdw plt:plt
    rbc:rbc rdw_cv:rdw_cv ret:ret ret_p:ret_p wbc:wbc
)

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
    for pair in "${trait_map[@]}"; do
        source_name="${pair%%:*}"
        trait="${pair##*:}"
        sumstats="$SUMSTATS_DIR/${source_name}_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz"
        [[ -s "$sumstats" ]] || { echo "Missing $sumstats" >&2; exit 1; }
        expected="$RESULTS_DIR/${trait}_baseline_plus_${stem}_ldsc.results"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$task_id" "$cell" "$annotation" "$stem" "$trait" "$sumstats" "$expected" >> "$TASKS_TSV"
        task_id=$((task_id + 1))
    done
done < <(tail -n +2 "$GM_MANIFEST")
[[ "$task_id" -eq 58 ]] || { echo "Expected 58 tasks, found $task_id" >&2; exit 1; }

export_common="WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RESULTS_DIR=$RESULTS_DIR"
h2_job="$(sbatch --parsable --job-name="fd_${CELL_TAG}29" --partition="$PARTITION" \
    --cpus-per-task="$CPUS" --mem="$MEMORY" --time="$TIME_LIMIT" \
    --array="0-57%${MAX_CONCURRENT}" \
    --export="ALL,$export_common,TASKS_TSV=$TASKS_TSV" \
    --output="$RUN_DIR/log/h2.%A_%a.out" --error="$RUN_DIR/log/h2.%A_%a.err" \
    "$WORKFLOW_ROOT/run_external_h2_task.sh")"

collect_job="$(sbatch --parsable --job-name="fd_${CELL_TAG}29_collect" --partition="$PARTITION" \
    --cpus-per-task=1 --mem=4G --time=01:00:00 \
    --dependency="afterok:$h2_job" \
    --output="$RUN_DIR/log/collect.%j.out" --error="$RUN_DIR/log/collect.%j.err" \
    --wrap="set -eu; python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$RESULTS_DIR' --manifest '$GM_MANIFEST' --output '$OUTPUT' --expected-rows 58")"

{
    printf 'stage\tjob_id\ttasks\tpartition\n'
    printf '%s_h2\t%s\t58\t%s\n' "$TARGET_CELL" "$h2_job" "$PARTITION"
    printf 'collect\t%s\t1\t%s\n' "$collect_job" "$PARTITION"
} > "$RUN_DIR/submission.tsv"

echo "${TARGET_CELL}_h2=$h2_job collect=$collect_job"
echo "run_dir=$RUN_DIR"
echo "output=$OUTPUT"
