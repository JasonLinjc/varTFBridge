#!/usr/bin/env bash
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow}"
SUMSTATS_DIR="${SUMSTATS_DIR:-/__vartfbridge__/ldsc/gwas_munged_29_blood_traits_rmMHC_N408112_20260819}"
CHROM_SIZES="${CHROM_SIZES:-/__vartfbridge__/shared/databases/golden_path_hg38/hg38.chrom.sizes}"
BEDTOOLS="${BEDTOOLS:-/__vartfbridge__/shared/software/bedtools/2.31.0/bedtools}"
SOURCE_REPLICATE="${SOURCE_REPLICATE:-FOODIE260818}"
REPLICATE="${LDSC_REPLICATE:-FOODIE260818EXT10}"
CELL="HepG2"
ANNOTATION="FP10"
SOURCE_STEM="${SOURCE_REPLICATE}.${CELL}.FOODIE.FPraw.hg38"
STEM="${REPLICATE}.${CELL}.FOODIE.${ANNOTATION}.hg38"
SOURCE_BED="$RUNS_ROOT/beds/$SOURCE_REPLICATE/${SOURCE_STEM}.bed3"
BED_DIR="$RUNS_ROOT/beds/$REPLICATE"
BED_FILE="$BED_DIR/${STEM}.bed3"
MANIFEST="$BED_DIR/manifest.tsv"
RUN_TAG="${RUN_TAG:-hepg2_fp10_29_$(date +%Y%m%d_%H%M%S)}"
RUN_DIR="$RUNS_ROOT/resume/$REPLICATE/$RUN_TAG"
RESULTS_DIR="$RUNS_ROOT/results/${REPLICATE}_${CELL}_29traits_N408112"
OUTPUT="$RUNS_ROOT/collect/${REPLICATE}_${CELL}_29traits_N408112_enrichment.tsv"
PARTITION="${SLURM_PARTITION:-cpu1}"
CPUS="${SLURM_CPUS:-4}"
ANNOT_MEMORY="${SLURM_ANNOT_MEMORY:-32G}"
H2_MEMORY="${SLURM_H2_MEMORY:-80G}"
ANNOT_TIME="${SLURM_ANNOT_TIME:-12:00:00}"
H2_TIME="${SLURM_H2_TIME:-06:00:00}"

if ! command -v sbatch >/dev/null 2>&1 && [[ -x /__vartfbridge__/slurm/sbatch ]]; then
    export PATH="/__vartfbridge__/slurm:$PATH"
fi
command -v sbatch >/dev/null || { echo "sbatch unavailable" >&2; exit 1; }
[[ -x "$BEDTOOLS" ]] || { echo "Missing bedtools: $BEDTOOLS" >&2; exit 1; }
[[ -s "$CHROM_SIZES" ]] || { echo "Missing chromosome sizes: $CHROM_SIZES" >&2; exit 1; }
[[ -s "$SOURCE_BED" ]] || { echo "Missing source BED: $SOURCE_BED" >&2; exit 1; }
[[ -x "$WORKFLOW_ROOT/run_external_annot_task.sh" ]] || { echo "Missing annotation task runner" >&2; exit 1; }
[[ -x "$WORKFLOW_ROOT/run_external_h2_task.sh" ]] || { echo "Missing h2 task runner" >&2; exit 1; }

mkdir -p "$BED_DIR" "$RUN_DIR/log" "$RESULTS_DIR" "$(dirname "$OUTPUT")"
"$BEDTOOLS" slop -i "$SOURCE_BED" -g "$CHROM_SIZES" -b 10 \
    | "$BEDTOOLS" sort -i - -g "$CHROM_SIZES" \
    | "$BEDTOOLS" merge -i - > "$BED_FILE"

source_intervals="$(awk 'END {print NR + 0}' "$SOURCE_BED")"
read -r output_intervals output_bp < <(
    awk '{n++; bp += $3 - $2} END {print n + 0, bp + 0}' "$BED_FILE"
)
[[ "$output_intervals" -ge 100 ]] || { echo "Too few intervals: $STEM" >&2; exit 1; }
checksum="$(sha256sum "$BED_FILE" | awk '{print $1}')"

printf 'cell\tcell_slug\tannotation\tstem\tsource_file\tsource_intervals\toutput_intervals\toutput_bp\tsha256\n' > "$MANIFEST"
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$CELL" "$CELL" "$ANNOTATION" "$STEM" "$SOURCE_BED" \
    "$source_intervals" "$output_intervals" "$output_bp" "$checksum" >> "$MANIFEST"

annot_dir="$RUNS_ROOT/split_annot/$STEM"
mkdir -p "$annot_dir"
cp -f "$BED_FILE" "$annot_dir/${STEM}.hg38.bed"

annot_tasks="$RUN_DIR/annot_tasks.tsv"
printf 'task_id\tcell\tannotation\tstem\tchromosome\n' > "$annot_tasks"
for chrom in $(seq 1 22); do
    printf '%s\t%s\t%s\t%s\t%s\n' "$((chrom - 1))" "$CELL" "$ANNOTATION" "$STEM" "$chrom" >> "$annot_tasks"
done

trait_map=(
    baso:baso baso_p:baso_p eo:eo eo_p:eo_p hct:hct hgb:hgb
    hlr:hlr hlr_p:hlr_p irf:irf lymph:lym lymph_p:lym_p mch:mch
    mchc:mchc mcv:mcv mono:mono mono_p:mono_p mpv:mpv mrv:mrv
    mscv:mscv neut:neut neut_p:neut_p pct:pct pdw:pdw plt:plt
    rbc:rbc rdw_cv:rdw_cv ret:ret ret_p:ret_p wbc:wbc
)

h2_tasks="$RUN_DIR/h2_tasks.tsv"
printf 'task_id\tcell\tannotation\tstem\ttrait\tsumstats\texpected_result\n' > "$h2_tasks"
task_id=0
for pair in "${trait_map[@]}"; do
    source_name="${pair%%:*}"
    trait="${pair##*:}"
    sumstats="$SUMSTATS_DIR/${source_name}_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz"
    expected="$RESULTS_DIR/${trait}_baseline_plus_${STEM}_ldsc.results"
    [[ -s "$sumstats" ]] || { echo "Missing sumstats: $sumstats" >&2; exit 1; }
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$task_id" "$CELL" "$ANNOTATION" "$STEM" "$trait" "$sumstats" "$expected" >> "$h2_tasks"
    task_id=$((task_id + 1))
done
[[ "$task_id" -eq 29 ]] || { echo "Expected 29 h2 tasks" >&2; exit 1; }

common="WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RUNS_ROOT=$RUNS_ROOT"
annot_job="$(sbatch --parsable --job-name=fd_hepg2_fp10a --partition="$PARTITION" \
    --array=0-21%22 --cpus-per-task="$CPUS" --mem="$ANNOT_MEMORY" --time="$ANNOT_TIME" \
    --export="ALL,$common,TASKS_TSV=$annot_tasks" \
    --output="$RUN_DIR/log/annot.%A_%a.out" --error="$RUN_DIR/log/annot.%A_%a.err" \
    "$WORKFLOW_ROOT/run_external_annot_task.sh")"

h2_job="$(sbatch --parsable --job-name=fd_hepg2_fp10h2 --partition="$PARTITION" \
    --dependency="afterok:$annot_job" --array=0-28%29 \
    --cpus-per-task="$CPUS" --mem="$H2_MEMORY" --time="$H2_TIME" \
    --export="ALL,WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RESULTS_DIR=$RESULTS_DIR,TASKS_TSV=$h2_tasks" \
    --output="$RUN_DIR/log/h2.%A_%a.out" --error="$RUN_DIR/log/h2.%A_%a.err" \
    "$WORKFLOW_ROOT/run_external_h2_task.sh")"

collect_job="$(sbatch --parsable --job-name=fd_hepg2_fp10collect --partition="$PARTITION" \
    --dependency="afterok:$h2_job" --cpus-per-task=1 --mem=4G --time=01:00:00 \
    --output="$RUN_DIR/log/collect.%j.out" --error="$RUN_DIR/log/collect.%j.err" \
    --wrap="set -eu; python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$RESULTS_DIR' --manifest '$MANIFEST' --output '$OUTPUT' --expected-rows 29")"

printf 'cell\tpartition\tannotation_job\th2_job\tcollector_job\toutput\n' > "$RUN_DIR/submission.tsv"
printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$CELL" "$PARTITION" "$annot_job" "$h2_job" "$collect_job" "$OUTPUT" \
    | tee -a "$RUN_DIR/submission.tsv"
echo "run_dir=$RUN_DIR"
