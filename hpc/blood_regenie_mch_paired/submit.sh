#!/usr/bin/env bash
set -euo pipefail
ROOT=$1
SOURCE_SHA=$2
SBATCH=/__vartfbridge__/slurm/sbatch
PARTITION=${SLURM_PARTITION:-cpu1,cpu2}
MEMORY_PARTITION=${GWFM_MEMORY_PARTITION:-fat,sugon}
mkdir -p "$ROOT/log" "$ROOT/run_metadata" "$ROOT/qc" "$ROOT/status" "$ROOT/results" "$ROOT/imputed"
[[ ! -e "$ROOT/run_metadata/submission.tsv" ]]
[[ -s "$ROOT/source/MCH.site_all_site_all_var_result.2025-08-06.txt" ]]
printf 'stage\tjob_id\n' > "$ROOT/run_metadata/submission.tsv"
prep=$("$SBATCH" --parsable --job-name=mch_pair_prepare --partition="$PARTITION" \
    --cpus-per-task=4 --mem=96G --time=06:00:00 --chdir="$ROOT" \
    --output="$ROOT/log/prepare.%j.out" --error="$ROOT/log/prepare.%j.err" \
    "$ROOT/workflow/prepare.sh" "$ROOT" "$SOURCE_SHA")
printf 'prepare\t%s\n' "$prep" >> "$ROOT/run_metadata/submission.tsv"
impute=$("$SBATCH" --parsable --job-name=mch_pair_impute --partition="$MEMORY_PARTITION" \
    --cpus-per-task=8 --mem=800G --time=2-00:00:00 --chdir="$ROOT" --dependency="afterok:$prep" \
    --output="$ROOT/log/impute.%j.out" --error="$ROOT/log/impute.%j.err" \
    "$ROOT/workflow/impute.sh" "$ROOT")
printf 'shared_imputation\t%s\n' "$impute" >> "$ROOT/run_metadata/submission.tsv"
pair=$("$SBATCH" --parsable --job-name=mch_pair_gwfm --partition="$MEMORY_PARTITION" \
    --cpus-per-task=32 --mem=800G --time=3-00:00:00 --chdir="$ROOT" --array=0-1%2 --dependency="afterok:$impute" \
    --output="$ROOT/log/pair.%A_%a.out" --error="$ROOT/log/pair.%A_%a.err" \
    "$ROOT/workflow/run.sh" "$ROOT")
printf 'paired_gwfm\t%s\n' "$pair" >> "$ROOT/run_metadata/submission.tsv"
compare=$("$SBATCH" --parsable --job-name=mch_pair_compare --partition="$PARTITION" \
    --cpus-per-task=2 --mem=16G --time=04:00:00 --chdir="$ROOT" --dependency="afterany:$pair" \
    --output="$ROOT/log/compare.%j.out" --error="$ROOT/log/compare.%j.err" \
    "$ROOT/workflow/compare.sh" "$ROOT")
printf 'compare\t%s\n' "$compare" >> "$ROOT/run_metadata/submission.tsv"
printf 'source_sha256\t%s\nseed\t20260908\nchain_length\t3000\nburn_in\t1000\npaired_input\tshared_imputed_ma\n' "$SOURCE_SHA" > "$ROOT/run_metadata/design.tsv"
sha256sum "$ROOT/workflow/prepare.py" "$ROOT/workflow/run.sh" "$ROOT/workflow/impute.sh" "$ROOT/workflow/compare.py" > "$ROOT/run_metadata/workflow.sha256"
cat "$ROOT/run_metadata/submission.tsv"
