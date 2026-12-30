#!/usr/bin/env bash
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow}"
SUMSTATS_DIR="${SUMSTATS_DIR:-/__vartfbridge__/ldsc/gwas_munged_29_blood_traits_rmMHC_N408112_20260819}"
REPLICATE="${LDSC_REPLICATE:-FOODIE260818EXT1020}"
MANIFEST="$RUNS_ROOT/beds/$REPLICATE/manifest.tsv"
RUN_TAG="${RUN_TAG:-fp10_fp20_29_$(date +%Y%m%d_%H%M%S)}"
RUN_DIR="$RUNS_ROOT/resume/$REPLICATE/$RUN_TAG"
CPUS="${SLURM_CPUS:-4}"
ANNOT_MEMORY="${SLURM_ANNOT_MEMORY:-32G}"
H2_MEMORY="${SLURM_H2_MEMORY:-80G}"
ANNOT_TIME="${SLURM_ANNOT_TIME:-12:00:00}"
H2_TIME="${SLURM_H2_TIME:-06:00:00}"
ANNOT_CONCURRENT="${SLURM_ANNOT_CONCURRENT:-22}"
H2_CONCURRENT="${SLURM_H2_CONCURRENT:-29}"

if ! command -v sbatch >/dev/null 2>&1 && [[ -x /__vartfbridge__/slurm/sbatch ]]; then
    export PATH="/__vartfbridge__/slurm:$PATH"
fi
command -v sbatch >/dev/null || { echo "sbatch unavailable" >&2; exit 1; }
[[ -s "$MANIFEST" ]] || { echo "Missing manifest: $MANIFEST" >&2; exit 1; }
[[ -x "$WORKFLOW_ROOT/run_external_annot_task.sh" ]] || { echo "Missing annotation task runner" >&2; exit 1; }
[[ -x "$WORKFLOW_ROOT/run_external_h2_task.sh" ]] || { echo "Missing h2 task runner" >&2; exit 1; }
mkdir -p "$RUN_DIR"

trait_map=(
    baso:baso baso_p:baso_p eo:eo eo_p:eo_p hct:hct hgb:hgb
    hlr:hlr hlr_p:hlr_p irf:irf lymph:lym lymph_p:lym_p mch:mch
    mchc:mchc mcv:mcv mono:mono mono_p:mono_p mpv:mpv mrv:mrv
    mscv:mscv neut:neut neut_p:neut_p pct:pct pdw:pdw plt:plt
    rbc:rbc rdw_cv:rdw_cv ret:ret ret_p:ret_p wbc:wbc
)

submit_cell() {
    local cell="$1"
    local partition="$2"
    local cell_dir="$RUN_DIR/$cell"
    local cell_manifest="$cell_dir/manifest.tsv"
    local annot_tasks="$cell_dir/annot_tasks.tsv"
    local h2_tasks="$cell_dir/h2_tasks.tsv"
    local results_dir="$RUNS_ROOT/results/${REPLICATE}_${cell}_29traits_N408112"
    local output="$RUNS_ROOT/collect/${REPLICATE}_${cell}_29traits_N408112_enrichment.tsv"
    mkdir -p "$cell_dir/log" "$results_dir" "$(dirname "$output")"

    awk -F '\t' -v cell="$cell" 'NR == 1 || $1 == cell' "$MANIFEST" > "$cell_manifest"
    [[ "$(awk 'END {print NR}' "$cell_manifest")" -eq 3 ]] || {
        echo "Expected FP10/FP20 rows for $cell" >&2
        exit 1
    }

    printf 'task_id\tcell\tannotation\tstem\tchromosome\n' > "$annot_tasks"
    local task_id=0
    while IFS=$'\t' read -r row_cell cell_slug annotation stem source_file rest; do
        [[ "$row_cell" == "$cell" ]] || continue
        local bed_file="$RUNS_ROOT/beds/$REPLICATE/${stem}.bed3"
        local annot_dir="$RUNS_ROOT/split_annot/$stem"
        [[ -s "$bed_file" ]] || { echo "Missing BED: $bed_file" >&2; exit 1; }
        mkdir -p "$annot_dir"
        cp -f "$bed_file" "$annot_dir/${stem}.hg38.bed"
        for chrom in $(seq 1 22); do
            printf '%s\t%s\t%s\t%s\t%s\n' "$task_id" "$cell" "$annotation" "$stem" "$chrom" >> "$annot_tasks"
            task_id=$((task_id + 1))
        done
    done < <(tail -n +2 "$cell_manifest")
    [[ "$task_id" -eq 44 ]] || { echo "Expected 44 annotation tasks for $cell" >&2; exit 1; }

    printf 'task_id\tcell\tannotation\tstem\ttrait\tsumstats\texpected_result\n' > "$h2_tasks"
    task_id=0
    while IFS=$'\t' read -r row_cell cell_slug annotation stem source_file rest; do
        [[ "$row_cell" == "$cell" ]] || continue
        for pair in "${trait_map[@]}"; do
            local source_name="${pair%%:*}"
            local trait="${pair##*:}"
            local sumstats="$SUMSTATS_DIR/${source_name}_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz"
            local expected="$results_dir/${trait}_baseline_plus_${stem}_ldsc.results"
            [[ -s "$sumstats" ]] || { echo "Missing sumstats: $sumstats" >&2; exit 1; }
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
                "$task_id" "$cell" "$annotation" "$stem" "$trait" "$sumstats" "$expected" >> "$h2_tasks"
            task_id=$((task_id + 1))
        done
    done < <(tail -n +2 "$cell_manifest")
    [[ "$task_id" -eq 58 ]] || { echo "Expected 58 h2 tasks for $cell" >&2; exit 1; }

    local common="WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RUNS_ROOT=$RUNS_ROOT"
    local annot_job
    annot_job="$(sbatch --parsable --job-name="fd_${cell,,}_exta" --partition="$partition" \
        --array="0-43%${ANNOT_CONCURRENT}" --cpus-per-task="$CPUS" --mem="$ANNOT_MEMORY" --time="$ANNOT_TIME" \
        --export="ALL,$common,TASKS_TSV=$annot_tasks" \
        --output="$cell_dir/log/annot.%A_%a.out" --error="$cell_dir/log/annot.%A_%a.err" \
        "$WORKFLOW_ROOT/run_external_annot_task.sh")"

    local h2_job
    h2_job="$(sbatch --parsable --job-name="fd_${cell,,}_exth2" --partition="$partition" \
        --dependency="afterok:$annot_job" --array="0-57%${H2_CONCURRENT}" \
        --cpus-per-task="$CPUS" --mem="$H2_MEMORY" --time="$H2_TIME" \
        --export="ALL,WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RESULTS_DIR=$results_dir,TASKS_TSV=$h2_tasks" \
        --output="$cell_dir/log/h2.%A_%a.out" --error="$cell_dir/log/h2.%A_%a.err" \
        "$WORKFLOW_ROOT/run_external_h2_task.sh")"

    local collect_job
    collect_job="$(sbatch --parsable --job-name="fd_${cell,,}_extcollect" --partition="$partition" \
        --dependency="afterok:$h2_job" --cpus-per-task=1 --mem=4G --time=01:00:00 \
        --output="$cell_dir/log/collect.%j.out" --error="$cell_dir/log/collect.%j.err" \
        --wrap="set -eu; python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$results_dir' --manifest '$cell_manifest' --output '$output' --expected-rows 58")"

    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$cell" "$partition" "$annot_job" "$h2_job" "$collect_job" "$output"
}

printf 'cell\tpartition\tannotation_job\th2_job\tcollector_job\toutput\n' > "$RUN_DIR/submission.tsv"
submit_cell K562 cpu1 | tee -a "$RUN_DIR/submission.tsv"
submit_cell GM12878 cpu2 | tee -a "$RUN_DIR/submission.tsv"
echo "run_dir=$RUN_DIR"
