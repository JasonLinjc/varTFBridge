#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PIPELINE_ROOT=/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline
GLOBAL_CONFIG="$PIPELINE_ROOT/config.global.toml"
RUNS_ROOT=/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc
SOURCE_ROOT=/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/cfoot_prjna1140376
WORKFLOW_ROOT="$SCRIPT_DIR/common"
SUMSTATS_DIR=/__vartfbridge__/ldsc/gwas_munged_29_blood_traits_rmMHC_N408112_20260819
CHROM_SIZES=/__vartfbridge__/shared/databases/golden_path_hg38/hg38.chrom.sizes
BEDTOOLS=/__vartfbridge__/shared/software/bedtools/2.31.0/bedtools
REPLICATE=FOOTTRACK20260907
RUN_DIR="$RUNS_ROOT/resume/$REPLICATE/blood29_raw_ext10"
RESULTS_DIR="$RUNS_ROOT/results/${REPLICATE}_29traits_N408112"
OUTPUT="$RUNS_ROOT/collect/${REPLICATE}_29traits_N408112_enrichment.tsv"
MANIFEST="$RUNS_ROOT/beds/$REPLICATE/manifest.tsv"
SBATCH=/__vartfbridge__/slurm/sbatch
CPUS="${SLURM_CPUS:-8}"

if [[ -s "$RUN_DIR/submission.tsv" ]]; then
    echo "Existing submission; no duplicate jobs submitted."
    cat "$RUN_DIR/submission.tsv"
    exit 0
fi
for required in "$WORKFLOW_ROOT/run_external_annot_task.sh" \
    "$WORKFLOW_ROOT/run_external_h2_task.sh" "$WORKFLOW_ROOT/collect_foodie_ldsc.py" \
    "$GLOBAL_CONFIG" "$CHROM_SIZES"; do
    [[ -s "$required" ]] || { echo "Missing $required" >&2; exit 1; }
done
if [[ ! -s "$RUN_DIR/prepared.ok" ]]; then
    python3 "$SCRIPT_DIR/prepare.py" --source-root "$SOURCE_ROOT" \
        --runs-root "$RUNS_ROOT" --run-dir "$RUN_DIR" --sumstats-dir "$SUMSTATS_DIR" \
        --chrom-sizes "$CHROM_SIZES" --bedtools "$BEDTOOLS" --replicate "$REPLICATE"
fi
# Freeze the pipeline configuration used by all jobs in this run.
cp "$GLOBAL_CONFIG" "$RUN_DIR/config.global.toml"
GLOBAL_CONFIG="$RUN_DIR/config.global.toml"
mkdir -p "$(dirname "$OUTPUT")"
printf 'cell\tpartition\tannotation_job\th2_job\n' > "$RUN_DIR/submission.tsv"
H2_JOBS=()
for index in 0 1 2; do
    case "$index" in
        0) cell=HepG2; partition=cpu1,cpu2 ;;
        1) cell=K562; partition=cpu1,cpu2 ;;
        2) cell=HepG2_K562; partition=cpu1,cpu2 ;;
    esac
    first_annot=$((index * 44))
    last_annot=$((first_annot + 43))
    first_h2=$((index * 58))
    last_h2=$((first_h2 + 57))
    common="WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RUNS_ROOT=$RUNS_ROOT"
    annot_job="$("$SBATCH" --parsable --job-name="ft_${cell}_annot" --partition="$partition" \
        --array="${first_annot}-${last_annot}%22" --cpus-per-task="$CPUS" --mem=32G --time=12:00:00 \
        --export="ALL,$common,TASKS_TSV=$RUN_DIR/annot_tasks.tsv" \
        --output="$RUN_DIR/log/annot.%A_%a.out" --error="$RUN_DIR/log/annot.%A_%a.err" \
        "$WORKFLOW_ROOT/run_external_annot_task.sh")"
    annot_job="${annot_job%%;*}"
    printf '%s\tannotation\t%s\n' "$cell" "$annot_job" >> "$RUN_DIR/job_journal.tsv"
    h2_job="$("$SBATCH" --parsable --job-name="ft_${cell}_h2" --partition="$partition" \
        --dependency="afterok:$annot_job" --array="${first_h2}-${last_h2}%20" \
        --cpus-per-task="$CPUS" --mem=80G --time=06:00:00 \
        --export="ALL,$common,RESULTS_DIR=$RESULTS_DIR,TASKS_TSV=$RUN_DIR/h2_tasks.tsv" \
        --output="$RUN_DIR/log/h2.%A_%a.out" --error="$RUN_DIR/log/h2.%A_%a.err" \
        "$WORKFLOW_ROOT/run_external_h2_task.sh")"
    h2_job="${h2_job%%;*}"
    printf '%s\th2\t%s\n' "$cell" "$h2_job" >> "$RUN_DIR/job_journal.tsv"
    H2_JOBS+=("$h2_job")
    printf '%s\t%s\t%s\t%s\n' "$cell" "$partition" "$annot_job" "$h2_job" \
        | tee -a "$RUN_DIR/submission.tsv"
done
dependency="$(IFS=:; echo "${H2_JOBS[*]}")"
collect_job="$("$SBATCH" --parsable --job-name=ft_blood29_collect --partition=cpu1 \
    --dependency="afterok:$dependency" --cpus-per-task=1 --mem=4G --time=01:00:00 \
    --output="$RUN_DIR/log/collect.%j.out" --error="$RUN_DIR/log/collect.%j.err" \
    --wrap="set -eu; python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$RESULTS_DIR' --manifest '$MANIFEST' --output '$OUTPUT' --expected-rows 174")"
printf 'collector\t%s\n' "${collect_job%%;*}" | tee -a "$RUN_DIR/job_journal.tsv"
printf '%s\n' "$OUTPUT" > "$RUN_DIR/output_path.txt"
touch "$RUN_DIR/submitted.ok"
echo "run_dir=$RUN_DIR"
echo "output=$OUTPUT"
