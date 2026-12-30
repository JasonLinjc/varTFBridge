#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PIPELINE_ROOT=/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline
RUNS_ROOT=/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc
WORKFLOW_ROOT="$SCRIPT_DIR/common"
REPLICATE="${REPLICATE:-CBPFINEMO20260908}"
CELL="${CELL:-K562}"
RUN_DIR="$RUNS_ROOT/resume/$REPLICATE/blood29_raw_ext10"
RESULTS_DIR="$RUNS_ROOT/results/${REPLICATE}_29traits_N408112"
MANIFEST="$RUNS_ROOT/beds/$REPLICATE/manifest.tsv"
OUTPUT="$RUNS_ROOT/collect/${REPLICATE}_29traits_N408112_enrichment.tsv"
SUMSTATS_DIR=/__vartfbridge__/ldsc/gwas_munged_29_blood_traits_rmMHC_N408112_20260819
SBATCH=/__vartfbridge__/slurm/sbatch

# Exclusive launch claim prevents duplicate arrays even after partial submission.
mkdir "$SCRIPT_DIR/submission.claim" || {
    echo 'Launch already attempted: inspect job_journal.tsv and Slurm before recovery.' >&2
    exit 1
}
if [[ ! -s "$RUN_DIR/prepared.ok" ]]; then
    python3 "$SCRIPT_DIR/prepare.py" --input-dir "$SCRIPT_DIR/inputs" \
        --runs-root "$RUNS_ROOT" --run-dir "$RUN_DIR" \
        --sumstats-dir "$SUMSTATS_DIR" --replicate "$REPLICATE" --cell "$CELL"
fi
cp "$PIPELINE_ROOT/config.global.toml" "$RUN_DIR/config.global.toml"
GLOBAL_CONFIG="$RUN_DIR/config.global.toml"
sha256sum "$GLOBAL_CONFIG" "$WORKFLOW_ROOT"/* > "$RUN_DIR/workflow_sha256.txt"
common="WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RUNS_ROOT=$RUNS_ROOT"
annot_job="$("$SBATCH" --parsable --job-name=cbp_finemo_annot --partition=cpu1,cpu2 \
    --array=0-43%22 --cpus-per-task=8 --mem=32G --time=12:00:00 \
    --export="ALL,$common,TASKS_TSV=$RUN_DIR/annot_tasks.tsv" \
    --output="$RUN_DIR/log/annot.%A_%a.out" --error="$RUN_DIR/log/annot.%A_%a.err" \
    "$WORKFLOW_ROOT/run_external_annot_task.sh")"
annot_job="${annot_job%%;*}"
printf 'annotation\t%s\n' "$annot_job" | tee -a "$RUN_DIR/job_journal.tsv"
h2_job="$("$SBATCH" --parsable --job-name=cbp_finemo_h2 --partition=cpu1,cpu2 \
    --dependency="afterok:$annot_job" --array=0-57%20 --cpus-per-task=8 --mem=80G --time=06:00:00 \
    --export="ALL,$common,RESULTS_DIR=$RESULTS_DIR,TASKS_TSV=$RUN_DIR/h2_tasks.tsv" \
    --output="$RUN_DIR/log/h2.%A_%a.out" --error="$RUN_DIR/log/h2.%A_%a.err" \
    "$WORKFLOW_ROOT/run_external_h2_task.sh")"
h2_job="${h2_job%%;*}"
printf 'h2\t%s\n' "$h2_job" | tee -a "$RUN_DIR/job_journal.tsv"
collect_job="$("$SBATCH" --parsable --job-name=cbp_finemo_collect --partition=cpu1,cpu2 \
    --dependency="afterok:$h2_job" --cpus-per-task=1 --mem=4G --time=01:00:00 \
    --output="$RUN_DIR/log/collect.%j.out" --error="$RUN_DIR/log/collect.%j.err" \
    --wrap="set -eu; python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$RESULTS_DIR' --manifest '$MANIFEST' --output '$OUTPUT' --expected-rows 58")"
printf 'collector\t%s\n' "${collect_job%%;*}" | tee -a "$RUN_DIR/job_journal.tsv"
printf '%s\n' "$OUTPUT" > "$RUN_DIR/output_path.txt"
touch "$RUN_DIR/submitted.ok"
