#!/usr/bin/env bash
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow}"
SUMSTATS_DIR="${SUMSTATS_DIR:-/__vartfbridge__/ldsc/gwas_munged_29_blood_traits_rmMHC_N408112_20260819}"
DNASE_MANIFEST="$RUNS_ROOT/beds/DNASEFP29/manifest.tsv"
FOODIE_MANIFEST="$RUNS_ROOT/beds/FOODIE260818/manifest.tsv"
RUN_TAG="${RUN_TAG:-dnase_ndr_29_$(date +%Y%m%d_%H%M%S)}"
RUN_DIR="$RUNS_ROOT/resume/FOODIE260818_29/$RUN_TAG"
CPUS="${SLURM_CPUS:-4}"
MEMORY="${SLURM_MEMORY:-80G}"
TIME_LIMIT="${SLURM_TIME:-06:00:00}"
MAX_CONCURRENT="${SLURM_MAX_CONCURRENT:-29}"
ANNOT_MAX_CONCURRENT="${SLURM_ANNOT_MAX_CONCURRENT:-8}"

if ! command -v sbatch >/dev/null 2>&1 && [[ -x /__vartfbridge__/slurm/sbatch ]]; then
    export PATH="/__vartfbridge__/slurm:$PATH"
fi
command -v sbatch >/dev/null || { echo "sbatch unavailable" >&2; exit 1; }
[[ -s "$DNASE_MANIFEST" ]] || { echo "Missing $DNASE_MANIFEST" >&2; exit 1; }
[[ -s "$FOODIE_MANIFEST" ]] || { echo "Missing $FOODIE_MANIFEST" >&2; exit 1; }
[[ -x "$WORKFLOW_ROOT/run_external_h2_task.sh" ]] || { echo "Missing task runner" >&2; exit 1; }
mkdir -p "$RUN_DIR/log"

trait_map=(
    baso:baso baso_p:baso_p eo:eo eo_p:eo_p hct:hct hgb:hgb
    hlr:hlr hlr_p:hlr_p irf:irf lymph:lym lymph_p:lym_p mch:mch
    mchc:mchc mcv:mcv mono:mono mono_p:mono_p mpv:mpv mrv:mrv
    mscv:mscv neut:neut neut_p:neut_p pct:pct pdw:pdw plt:plt
    rbc:rbc rdw_cv:rdw_cv ret:ret ret_p:ret_p wbc:wbc
)

printf 'stage\tcell\tjob_id\ttasks\tpartition\n' > "$RUN_DIR/submission.tsv"

for cell in K562 GM12878; do
    if [[ "$cell" == K562 ]]; then
        partition=cpu1
        accession=ENCFF771QAQ
    else
        partition=cpu2
        accession=ENCFF219AYP
    fi

    cell_tag="$(printf '%s' "$cell" | tr '[:upper:]' '[:lower:]')"
    dnase_stem="DNASEFP29.${cell}.DNaseFP.${accession}.hg38"
    ndr_stem="FOODIE260818.${cell}.FOODIE.NDRraw.hg38"
    cell_manifest="$RUN_DIR/manifest.${cell}.tsv"
    tasks_tsv="$RUN_DIR/tasks.${cell}.tsv"
    results_dir="$RUNS_ROOT/results/FOODIE260818_${cell}_DNASEFP_NDR_29traits_N408112"
    output="$RUNS_ROOT/collect/FOODIE260818_${cell}_DNASEFP_NDR_29traits_N408112_enrichment.tsv"
    mkdir -p "$results_dir"

    head -n 1 "$FOODIE_MANIFEST" > "$cell_manifest"
    awk -F '\t' -v cell="$cell" '$2 == cell && $3 == "NDRraw"' "$FOODIE_MANIFEST" >> "$cell_manifest"
    awk -F '\t' -v cell="$cell" '$2 == cell && $3 == "DNaseFP"' "$DNASE_MANIFEST" >> "$cell_manifest"
    [[ "$(awk 'END {print NR}' "$cell_manifest")" -eq 3 ]] || {
        echo "Expected NDRraw and DNaseFP manifest rows for $cell" >&2
        exit 1
    }

    for chrom in $(seq 1 22); do
        [[ -s "$RUNS_ROOT/split_annot/$ndr_stem/${ndr_stem}.${chrom}.l2.ldscore.gz" ]] || {
            echo "Missing NDR LD score: $ndr_stem chr$chrom" >&2
            exit 1
        }
    done

    printf 'task_id\tcell\tannotation\tstem\ttrait\tsumstats\texpected_result\n' > "$tasks_tsv"
    task_id=0
    while IFS=$'\t' read -r manifest_cell cell_slug annotation stem rest; do
        [[ "$manifest_cell" == "$cell" ]] || continue
        for pair in "${trait_map[@]}"; do
            source_name="${pair%%:*}"
            trait="${pair##*:}"
            sumstats="$SUMSTATS_DIR/${source_name}_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz"
            [[ -s "$sumstats" ]] || { echo "Missing $sumstats" >&2; exit 1; }
            expected="$results_dir/${trait}_baseline_plus_${stem}_ldsc.results"
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
                "$task_id" "$cell" "$annotation" "$stem" "$trait" "$sumstats" "$expected" >> "$tasks_tsv"
            task_id=$((task_id + 1))
        done
    done < <(tail -n +2 "$cell_manifest")
    [[ "$task_id" -eq 58 ]] || { echo "Expected 58 tasks for $cell, found $task_id" >&2; exit 1; }

    annot_job="$(sbatch --parsable --job-name="fd_${cell_tag}_dnase_annot" --partition="$partition" \
        --cpus-per-task="$CPUS" --mem=40G --time=08:00:00 \
        --array="1-22%${ANNOT_MAX_CONCURRENT}" \
        --output="$RUN_DIR/log/annot.${cell}.%A_%a.out" --error="$RUN_DIR/log/annot.${cell}.%A_%a.err" \
        --wrap="set -eu; export PYTHONNOUSERSITE=1; export PYTHONPATH='$PIPELINE_ROOT:$PIPELINE_ROOT/.deps'; python3 '$WORKFLOW_ROOT/run_external_annot_chrom.py' --pipeline-root '$PIPELINE_ROOT' --global-config '$GLOBAL_CONFIG' --stem '$dnase_stem' --chrom \"\$SLURM_ARRAY_TASK_ID\" --threads '$CPUS'")"

    export_common="WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RESULTS_DIR=$results_dir"
    h2_job="$(sbatch --parsable --job-name="fd_${cell_tag}_dnase_ndr29" --partition="$partition" \
        --cpus-per-task="$CPUS" --mem="$MEMORY" --time="$TIME_LIMIT" \
        --dependency="afterok:$annot_job" --array="0-57%${MAX_CONCURRENT}" \
        --export="ALL,$export_common,TASKS_TSV=$tasks_tsv" \
        --output="$RUN_DIR/log/h2.${cell}.%A_%a.out" --error="$RUN_DIR/log/h2.${cell}.%A_%a.err" \
        "$WORKFLOW_ROOT/run_external_h2_task.sh")"

    collect_job="$(sbatch --parsable --job-name="fd_${cell_tag}_dnase_ndr_collect" --partition="$partition" \
        --cpus-per-task=1 --mem=4G --time=01:00:00 --dependency="afterok:$h2_job" \
        --output="$RUN_DIR/log/collect.${cell}.%j.out" --error="$RUN_DIR/log/collect.${cell}.%j.err" \
        --wrap="set -eu; python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$results_dir' --manifest '$cell_manifest' --output '$output' --expected-rows 58")"

    printf 'annot\t%s\t%s\t22\t%s\n' "$cell" "$annot_job" "$partition" >> "$RUN_DIR/submission.tsv"
    printf 'h2\t%s\t%s\t58\t%s\n' "$cell" "$h2_job" "$partition" >> "$RUN_DIR/submission.tsv"
    printf 'collect\t%s\t%s\t1\t%s\n' "$cell" "$collect_job" "$partition" >> "$RUN_DIR/submission.tsv"
    echo "$cell annot=$annot_job h2=$h2_job collect=$collect_job output=$output"
done

echo "run_dir=$RUN_DIR"
