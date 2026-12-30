#!/usr/bin/env bash
set -euo pipefail
WORKFLOW_DIR="$(cd "$(dirname "$0")" && pwd)"
BASE=/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline_runs/chrombpnet/GM12878_ATAC/chrombpnet_model
RUN_DIR=/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/chrombpnet_finemo/GM12878_ATAC_20260908
SBATCH=/__vartfbridge__/slurm/sbatch
mkdir "$WORKFLOW_DIR/submission.claim" || { echo 'Launch already attempted; inspect journal before recovery.' >&2; exit 1; }
python3 "$WORKFLOW_DIR/prepare.py" --base "$BASE" --run-dir "$RUN_DIR"
sha256sum "$WORKFLOW_DIR"/*.py "$WORKFLOW_DIR"/*.sh > "$RUN_DIR/provenance/workflow.sha256"
common="ALL,BASE=$BASE,RUN_DIR=$RUN_DIR,WORKFLOW_DIR=$WORKFLOW_DIR"
annot_job="$("$SBATCH" --parsable --job-name=gm_cbp_contrib --partition=gpu2 --gres=gpu:1 \
    --cpus-per-task=8 --mem=48G --time=08:00:00 --array=0-9%4 --export="$common" \
    --output="$RUN_DIR/log/contrib.%A_%a.out" --error="$RUN_DIR/log/contrib.%A_%a.err" \
    "$WORKFLOW_DIR/contribs.sh")"
annot_job="${annot_job%%;*}"
printf 'contributions\t%s\n' "$annot_job" | tee -a "$RUN_DIR/job_journal.tsv"
hit_job="$("$SBATCH" --parsable --job-name=gm_finemo_hits --partition=gpu2 --gres=gpu:1 \
    --cpus-per-task=8 --mem=96G --time=08:00:00 --dependency="afterok:$annot_job" --export="$common" \
    --output="$RUN_DIR/log/finemo.%j.out" --error="$RUN_DIR/log/finemo.%j.err" \
    "$WORKFLOW_DIR/finemo.sh")"
printf 'finemo\t%s\n' "${hit_job%%;*}" | tee -a "$RUN_DIR/job_journal.tsv"
touch "$RUN_DIR/submitted.ok"
echo "run_dir=$RUN_DIR"
