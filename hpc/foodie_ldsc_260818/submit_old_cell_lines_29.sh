#!/usr/bin/env bash
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow}"
SUMSTATS_DIR="${SUMSTATS_DIR:-/__vartfbridge__/ldsc/gwas_munged_29_blood_traits_rmMHC_N408112_20260819}"
MANIFEST="${MANIFEST:-$WORKFLOW_ROOT/old_cell_lines_29_manifest.tsv}"
RUN_TAG="${RUN_TAG:-old_cell_lines_29_$(date +%Y%m%d_%H%M%S)}"
RUN_DIR="$RUNS_ROOT/resume/FOODIEOLD29/$RUN_TAG"
RESULTS_DIR="$RUNS_ROOT/results/FOODIEOLD29_29traits"
OUTPUT="$RUNS_ROOT/collect/FOODIE_old_K562_GM12878_29traits_enrichment.tsv"
CPUS="${SLURM_CPUS:-4}"
MEMORY="${SLURM_MEMORY:-80G}"
TIME_LIMIT="${SLURM_TIME:-06:00:00}"
MAX_PER_CELL="${SLURM_MAX_PER_CELL:-2}"

if ! command -v sbatch >/dev/null 2>&1 && [[ -x /__vartfbridge__/slurm/sbatch ]]; then
    export PATH="/__vartfbridge__/slurm:$PATH"
fi
command -v sbatch >/dev/null || { echo "sbatch unavailable" >&2; exit 1; }
[[ -s "$MANIFEST" ]] || { echo "Missing manifest: $MANIFEST" >&2; exit 1; }
mkdir -p "$RUN_DIR/log" "$RESULTS_DIR" "$(dirname "$OUTPUT")"

trait_map=(
    baso:baso baso_p:baso_p eo:eo eo_p:eo_p hct:hct hgb:hgb
    hlr:hlr hlr_p:hlr_p irf:irf lymph:lym lymph_p:lym_p mch:mch
    mchc:mchc mcv:mcv mono:mono mono_p:mono_p mpv:mpv mrv:mrv
    mscv:mscv neut:neut neut_p:neut_p pct:pct pdw:pdw plt:plt
    rbc:rbc rdw_cv:rdw_cv ret:ret ret_p:ret_p wbc:wbc
)

build_tasks() {
    local cell=$1
    local output=$2
    printf 'task_id\tcell\tannotation\tstem\ttrait\tsumstats\texpected_result\n' > "$output"
    local task_id=0
    while IFS=$'\t' read -r manifest_cell cell_slug annotation stem rest; do
        [[ "$manifest_cell" == "$cell" ]] || continue
        for pair in "${trait_map[@]}"; do
            source_name="${pair%%:*}"
            trait="${pair##*:}"
            sumstats="$SUMSTATS_DIR/${source_name}_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz"
            [[ -s "$sumstats" ]] || { echo "Missing $sumstats" >&2; exit 1; }
            expected="$RESULTS_DIR/${trait}_baseline_plus_${stem}_ldsc.results"
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
                "$task_id" "$cell" "$annotation" "$stem" "$trait" "$sumstats" "$expected" >> "$output"
            task_id=$((task_id + 1))
        done
    done < <(tail -n +2 "$MANIFEST")
    [[ "$task_id" -eq 58 ]] || { echo "Expected 58 tasks for $cell, found $task_id" >&2; exit 1; }
}

K_TASKS="$RUN_DIR/tasks.K562.tsv"
GM_TASKS="$RUN_DIR/tasks.GM12878.tsv"
build_tasks K562 "$K_TASKS"
build_tasks GM12878 "$GM_TASKS"

export_common="WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RESULTS_DIR=$RESULTS_DIR"
k_job="$(sbatch --parsable --job-name=fd_old29_k --partition=cpu1 \
    --cpus-per-task="$CPUS" --mem="$MEMORY" --time="$TIME_LIMIT" \
    --array="0-57%${MAX_PER_CELL}" \
    --export="ALL,$export_common,TASKS_TSV=$K_TASKS" \
    --output="$RUN_DIR/log/k.%A_%a.out" --error="$RUN_DIR/log/k.%A_%a.err" \
    "$WORKFLOW_ROOT/run_external_h2_task.sh")"

gm_annot_jobs=()
while IFS=$'\t' read -r cell cell_slug annotation stem rest; do
    [[ "$cell" == GM12878 ]] || continue
    safe="$(printf '%s' "$annotation" | tr -c 'A-Za-z0-9' '_')"
    job="$(sbatch --parsable --job-name="fd_oldgm_${safe}" --partition=cpu2 \
        --cpus-per-task="$CPUS" --mem=32G --time=12:00:00 \
        --output="$RUN_DIR/log/annot.${safe}.%j.out" \
        --error="$RUN_DIR/log/annot.${safe}.%j.err" \
        --wrap="set -eu; cd '$PIPELINE_ROOT'; export PYTHONNOUSERSITE=1; export PYTHONPATH='$PIPELINE_ROOT:$PIPELINE_ROOT/.deps'; python3 runners/run_gwas_ldsc.py --global-config '$GLOBAL_CONFIG' --threads '$CPUS' --stem '$stem' annot-l2")"
    gm_annot_jobs+=("$job")
done < <(tail -n +2 "$MANIFEST")
[[ "${#gm_annot_jobs[@]}" -eq 2 ]] || { echo "Expected two GM annotation jobs" >&2; exit 1; }
gm_dependency="$(IFS=:; echo "${gm_annot_jobs[*]}")"

gm_job="$(sbatch --parsable --job-name=fd_old29_gm --partition=cpu2 \
    --cpus-per-task="$CPUS" --mem="$MEMORY" --time="$TIME_LIMIT" \
    --array="0-57%${MAX_PER_CELL}" --dependency="afterok:$gm_dependency" \
    --export="ALL,$export_common,TASKS_TSV=$GM_TASKS" \
    --output="$RUN_DIR/log/gm.%A_%a.out" --error="$RUN_DIR/log/gm.%A_%a.err" \
    "$WORKFLOW_ROOT/run_external_h2_task.sh")"

collect_job="$(sbatch --parsable --job-name=fd_old29_collect --partition=cpu1 \
    --cpus-per-task=1 --mem=4G --time=01:00:00 \
    --dependency="afterok:$k_job:$gm_job" \
    --output="$RUN_DIR/log/collect.%j.out" --error="$RUN_DIR/log/collect.%j.err" \
    --wrap="set -eu; python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$RESULTS_DIR' --manifest '$MANIFEST' --output '$OUTPUT' --expected-rows 116")"

printf 'stage\tjob_id\ttasks\tpartition\n' > "$RUN_DIR/submission.tsv"
printf 'K562_h2\t%s\t58\tcpu1\n' "$k_job" >> "$RUN_DIR/submission.tsv"
printf 'GM12878_annot_FPraw\t%s\t1\tcpu2\n' "${gm_annot_jobs[0]}" >> "$RUN_DIR/submission.tsv"
printf 'GM12878_annot_FP50\t%s\t1\tcpu2\n' "${gm_annot_jobs[1]}" >> "$RUN_DIR/submission.tsv"
printf 'GM12878_h2\t%s\t58\tcpu2\n' "$gm_job" >> "$RUN_DIR/submission.tsv"
printf 'collect\t%s\t1\tcpu1\n' "$collect_job" >> "$RUN_DIR/submission.tsv"

echo "K562_h2=$k_job GM_annotations=$gm_dependency GM12878_h2=$gm_job collect=$collect_job"
echo "run_dir=$RUN_DIR"
echo "output=$OUTPUT"
