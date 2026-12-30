#!/usr/bin/env bash
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow}"
SUMSTATS_DIR="${SUMSTATS_DIR:-/__vartfbridge__/ldsc/gwas_munged_29_blood_traits_rmMHC_N408112_20260819}"
REPLICATE="${REPLICATE:-K562FOODIESHUFFLE10S20260904}"
MANIFEST="$RUNS_ROOT/beds/$REPLICATE/manifest.tsv"
RUN_TAG="${RUN_TAG:-k562_foodie_fp10_shuffle_$(date +%Y%m%d_%H%M%S)}"
RUN_DIR="$RUNS_ROOT/resume/$REPLICATE/$RUN_TAG"
RESULTS_DIR="$RUNS_ROOT/results/${REPLICATE}_29traits_N408112"
OUTPUT="$RUNS_ROOT/collect/${REPLICATE}_29traits_N408112_enrichment.tsv"
CPUS="${SLURM_CPUS:-4}"
MEMORY="${SLURM_MEMORY:-80G}"
TIME_LIMIT="${SLURM_TIME:-06:00:00}"
MAX_CONCURRENT="${SLURM_MAX_CONCURRENT:-16}"

if ! command -v sbatch >/dev/null 2>&1 && [[ -x /__vartfbridge__/slurm/sbatch ]]; then
    export PATH="/__vartfbridge__/slurm:$PATH"
fi
command -v sbatch >/dev/null || { echo "sbatch unavailable" >&2; exit 1; }
[[ -s "$MANIFEST" ]] || { echo "Missing $MANIFEST" >&2; exit 1; }
for runner in run_external_annot_task.sh run_external_h2_task.sh collect_foodie_ldsc.py; do
    [[ -s "$WORKFLOW_ROOT/$runner" ]] || { echo "Missing $WORKFLOW_ROOT/$runner" >&2; exit 1; }
done
mkdir -p "$RUN_DIR/log" "$RESULTS_DIR"

read -r cell cell_slug annotation stem _ < <(tail -n 1 "$MANIFEST")
[[ "$cell" == "K562" && "$annotation" == "FP10shuffle" ]] || {
    echo "Unexpected manifest row: $cell $annotation" >&2
    exit 1
}

trait_map=(
    baso:baso baso_p:baso_p eo:eo eo_p:eo_p hct:hct hgb:hgb
    hlr:hlr hlr_p:hlr_p irf:irf lymph:lym lymph_p:lym_p mch:mch
    mchc:mchc mcv:mcv mono:mono mono_p:mono_p mpv:mpv mrv:mrv
    mscv:mscv neut:neut neut_p:neut_p pct:pct pdw:pdw plt:plt
    rbc:rbc rdw_cv:rdw_cv ret:ret ret_p:ret_p wbc:wbc
)

ANNOT_TASKS="$RUN_DIR/annot_tasks.tsv"
printf 'task_id\tcell\tannotation\tstem\tchrom\n' > "$ANNOT_TASKS"
for chrom in $(seq 1 22); do
    printf '%s\tK562\t%s\t%s\t%s\n' "$((chrom - 1))" "$annotation" "$stem" "$chrom" >> "$ANNOT_TASKS"
done

H2_TASKS="$RUN_DIR/h2_tasks.tsv"
printf 'task_id\tcell\tannotation\tstem\ttrait\tsumstats\texpected_result\n' > "$H2_TASKS"
task_id=0
for pair in "${trait_map[@]}"; do
    source_name="${pair%%:*}"
    trait="${pair##*:}"
    sumstats="$SUMSTATS_DIR/${source_name}_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz"
    [[ -s "$sumstats" ]] || { echo "Missing $sumstats" >&2; exit 1; }
    expected="$RESULTS_DIR/${trait}_baseline_plus_${stem}_ldsc.results"
    printf '%s\tK562\t%s\t%s\t%s\t%s\t%s\n' \
        "$task_id" "$annotation" "$stem" "$trait" "$sumstats" "$expected" >> "$H2_TASKS"
    task_id=$((task_id + 1))
done
[[ "$task_id" -eq 29 ]] || { echo "Expected 29 S-LDSC tasks" >&2; exit 1; }

annot_job="$(sbatch --parsable --job-name=k562_shuffle10_annot --partition=cpu1 \
    --cpus-per-task="$CPUS" --mem=40G --time=08:00:00 --array="0-21%16" \
    --export="ALL,TASKS_TSV=$ANNOT_TASKS,WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RUNS_ROOT=$RUNS_ROOT" \
    --output="$RUN_DIR/log/annot.%A_%a.out" --error="$RUN_DIR/log/annot.%A_%a.err" \
    "$WORKFLOW_ROOT/run_external_annot_task.sh")"

h2_job="$(sbatch --parsable --job-name=k562_shuffle10_h2 --partition=cpu1 \
    --cpus-per-task="$CPUS" --mem="$MEMORY" --time="$TIME_LIMIT" \
    --dependency="afterok:$annot_job" --array="0-28%${MAX_CONCURRENT}" \
    --export="ALL,TASKS_TSV=$H2_TASKS,WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RESULTS_DIR=$RESULTS_DIR" \
    --output="$RUN_DIR/log/h2.%A_%a.out" --error="$RUN_DIR/log/h2.%A_%a.err" \
    "$WORKFLOW_ROOT/run_external_h2_task.sh")"

collect_job="$(sbatch --parsable --job-name=k562_shuffle10_collect --partition=cpu1 \
    --cpus-per-task=1 --mem=4G --time=01:00:00 --dependency="afterok:$h2_job" \
    --output="$RUN_DIR/log/collect.%j.out" --error="$RUN_DIR/log/collect.%j.err" \
    --wrap="set -eu; python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$RESULTS_DIR' --manifest '$MANIFEST' --output '$OUTPUT' --expected-rows 29")"

printf 'stage\tjob_id\ttasks\tpartition\n' > "$RUN_DIR/submission.tsv"
printf 'annot\t%s\t22\tcpu1\n' "$annot_job" >> "$RUN_DIR/submission.tsv"
printf 'h2\t%s\t29\tcpu1\n' "$h2_job" >> "$RUN_DIR/submission.tsv"
printf 'collect\t%s\t1\tcpu1\n' "$collect_job" >> "$RUN_DIR/submission.tsv"
cat "$RUN_DIR/submission.tsv"
echo "run_dir=$RUN_DIR"
echo "output=$OUTPUT"
