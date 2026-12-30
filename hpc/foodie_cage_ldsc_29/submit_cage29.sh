#!/usr/bin/env bash
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
WORK_ROOT="${WORK_ROOT:-/__vartfbridge__/ldsc/FANTOM5_CAGE_FOODIE_FP10_29_260902}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow/cage29}"
SHARED_WORKFLOW_ROOT="${SHARED_WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow}"
SUMSTATS_DIR="${SUMSTATS_DIR:-/__vartfbridge__/ldsc/gwas_munged_29_blood_traits_rmMHC_N408112_20260819}"
REPLICATE="CAGEFP10BLOOD29"
BED_DIR="$RUNS_ROOT/beds/$REPLICATE"
MANIFEST="$BED_DIR/manifest.tsv"
STATUS_DIR="$WORK_ROOT/status"
RUN_DIR="$WORK_ROOT/run"
CPUS="${SLURM_CPUS:-4}"
ANNOT_MEMORY="${SLURM_ANNOT_MEMORY:-32G}"
H2_MEMORY="${SLURM_H2_MEMORY:-80G}"
ANNOT_TIME="${SLURM_ANNOT_TIME:-12:00:00}"
H2_TIME="${SLURM_H2_TIME:-08:00:00}"
ANNOT_CONCURRENT="${SLURM_ANNOT_CONCURRENT:-22}"
H2_CONCURRENT="${SLURM_H2_CONCURRENT:-29}"

if ! command -v sbatch >/dev/null 2>&1 && [[ -x /__vartfbridge__/slurm/sbatch ]]; then
    export PATH="/__vartfbridge__/slurm:$PATH"
fi
command -v sbatch >/dev/null || { echo "sbatch unavailable" >&2; exit 1; }
[[ -x "$SHARED_WORKFLOW_ROOT/run_external_annot_task.sh" ]] || { echo "Missing annotation runner" >&2; exit 1; }
[[ -x "$SHARED_WORKFLOW_ROOT/run_external_h2_task.sh" ]] || { echo "Missing h2 runner" >&2; exit 1; }
mkdir -p "$RUN_DIR/log" "$STATUS_DIR" "$BED_DIR"

if [[ -s "$STATUS_DIR/submission.tsv" ]]; then
    echo "Already submitted: $STATUS_DIR/submission.tsv"
    cat "$STATUS_DIR/submission.tsv"
    exit 0
fi

trait_map=(
    baso:baso baso_p:baso_p eo:eo eo_p:eo_p hct:hct hgb:hgb
    hlr:hlr hlr_p:hlr_p irf:irf lymph:lym lymph_p:lym_p mch:mch
    mchc:mchc mcv:mcv mono:mono mono_p:mono_p mpv:mpv mrv:mrv
    mscv:mscv neut:neut neut_p:neut_p pct:pct pdw:pdw plt:plt
    rbc:rbc rdw_cv:rdw_cv ret:ret ret_p:ret_p wbc:wbc
)
annotations=(CAGEactive CAGEpromoter CAGEdistal FP10xCAGEactive FP10xCAGEpromoter)

prepare_job="$(sbatch --parsable --job-name=fd_cage29_prepare --partition=cpu1 \
    --cpus-per-task=8 --mem=48G --time=12:00:00 \
    --export="ALL,WORK_ROOT=$WORK_ROOT,WORKFLOW_ROOT=$WORKFLOW_ROOT,RUNS_ROOT=$RUNS_ROOT" \
    --output="$RUN_DIR/log/prepare.%j.out" --error="$RUN_DIR/log/prepare.%j.err" \
    "$WORKFLOW_ROOT/prepare_cage_annotations.sh")"

printf 'stage\tcell\tjob_id\ttasks\tpartition\toutput\n' > "$STATUS_DIR/submission.tsv"
printf 'prepare\tALL\t%s\t1\tcpu1\t%s\n' "$prepare_job" "$MANIFEST" >> "$STATUS_DIR/submission.tsv"

submit_cell() {
    local cell="$1"
    local partition="$2"
    local cell_dir="$RUN_DIR/$cell"
    local annot_tasks="$cell_dir/annot_tasks.tsv"
    local h2_tasks="$cell_dir/h2_tasks.tsv"
    local cell_manifest="$cell_dir/manifest.tsv"
    local results_dir="$RUNS_ROOT/results/${REPLICATE}_${cell}_29traits_N408112"
    local output="$RUNS_ROOT/collect/${REPLICATE}_${cell}_29traits_N408112_enrichment.tsv"
    mkdir -p "$cell_dir" "$results_dir" "$(dirname "$output")"

    printf 'cell\tcell_slug\tannotation\tstem\tsource_file\tsource_intervals\toutput_intervals\toutput_bp\tsha256\n' > "$cell_manifest"
    for annotation in "${annotations[@]}"; do
        stem="$REPLICATE.${cell}.FANTOM5.${annotation}.hg38"
        printf '%s\t%s\t%s\t%s\t%s\t\t\t\t\n' \
            "$cell" "$cell" "$annotation" "$stem" "$WORK_ROOT/build/${cell}.${annotation}.bed3" \
            >> "$cell_manifest"
    done

    printf 'task_id\tcell\tannotation\tstem\tchromosome\n' > "$annot_tasks"
    task_id=0
    for annotation in "${annotations[@]}"; do
        stem="$REPLICATE.${cell}.FANTOM5.${annotation}.hg38"
        for chrom in $(seq 1 22); do
            printf '%s\t%s\t%s\t%s\t%s\n' "$task_id" "$cell" "$annotation" "$stem" "$chrom" >> "$annot_tasks"
            task_id=$((task_id + 1))
        done
    done
    [[ "$task_id" -eq 110 ]]

    printf 'task_id\tcell\tannotation\tstem\ttrait\tsumstats\texpected_result\n' > "$h2_tasks"
    task_id=0
    for annotation in "${annotations[@]}"; do
        stem="$REPLICATE.${cell}.FANTOM5.${annotation}.hg38"
        for pair in "${trait_map[@]}"; do
            source_name="${pair%%:*}"
            trait="${pair##*:}"
            sumstats="$SUMSTATS_DIR/${source_name}_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz"
            [[ -s "$sumstats" ]] || { echo "Missing $sumstats" >&2; exit 1; }
            expected="$results_dir/${trait}_baseline_plus_${stem}_ldsc.results"
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
                "$task_id" "$cell" "$annotation" "$stem" "$trait" "$sumstats" "$expected" >> "$h2_tasks"
            task_id=$((task_id + 1))
        done
    done
    [[ "$task_id" -eq 145 ]]

    common="WORKFLOW_ROOT=$SHARED_WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RUNS_ROOT=$RUNS_ROOT"
    annot_job="$(sbatch --parsable --job-name="fd_${cell,,}_cage29a" --partition="$partition" \
        --dependency="afterok:$prepare_job" --array="0-109%${ANNOT_CONCURRENT}" \
        --cpus-per-task="$CPUS" --mem="$ANNOT_MEMORY" --time="$ANNOT_TIME" \
        --export="ALL,$common,TASKS_TSV=$annot_tasks" \
        --output="$RUN_DIR/log/annot.${cell}.%A_%a.out" --error="$RUN_DIR/log/annot.${cell}.%A_%a.err" \
        "$SHARED_WORKFLOW_ROOT/run_external_annot_task.sh")"

    h2_job="$(sbatch --parsable --job-name="fd_${cell,,}_cage29h2" --partition="$partition" \
        --dependency="afterok:$annot_job" --array="0-144%${H2_CONCURRENT}" \
        --cpus-per-task="$CPUS" --mem="$H2_MEMORY" --time="$H2_TIME" \
        --export="ALL,WORKFLOW_ROOT=$SHARED_WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RESULTS_DIR=$results_dir,TASKS_TSV=$h2_tasks" \
        --output="$RUN_DIR/log/h2.${cell}.%A_%a.out" --error="$RUN_DIR/log/h2.${cell}.%A_%a.err" \
        "$SHARED_WORKFLOW_ROOT/run_external_h2_task.sh")"

    collect_job="$(sbatch --parsable --job-name="fd_${cell,,}_cage29collect" --partition="$partition" \
        --dependency="afterok:$h2_job" --cpus-per-task=1 --mem=4G --time=01:00:00 \
        --output="$RUN_DIR/log/collect.${cell}.%j.out" --error="$RUN_DIR/log/collect.${cell}.%j.err" \
        --wrap="set -eu; python3 '$SHARED_WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$results_dir' --manifest '$cell_manifest' --output '$output' --expected-rows 145")"

    printf 'annot\t%s\t%s\t110\t%s\t%s\n' "$cell" "$annot_job" "$partition" "$BED_DIR" >> "$STATUS_DIR/submission.tsv"
    printf 'h2\t%s\t%s\t145\t%s\t%s\n' "$cell" "$h2_job" "$partition" "$results_dir" >> "$STATUS_DIR/submission.tsv"
    printf 'collect\t%s\t%s\t1\t%s\t%s\n' "$cell" "$collect_job" "$partition" "$output" >> "$STATUS_DIR/submission.tsv"
}

submit_cell K562 cpu1
submit_cell GM12878 cpu2
submit_cell HepG2 cpu1
cat "$STATUS_DIR/submission.tsv"
