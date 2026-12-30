#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OUTPUT_ROOT="${OUTPUT_ROOT:-/__vartfbridge__/work/gctb_hg38_validation_mch_20260902}"
PARTITION="${SLURM_PARTITION:-cpu2}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"
mkdir -p "$OUTPUT_ROOT/log" "$OUTPUT_ROOT/run_metadata"

prep_job=$(
    "$SBATCH" --parsable --job-name=mch_hg38_prep --partition="$PARTITION" \
        --cpus-per-task=1 --mem=32G --time=06:00:00 \
        --output="$OUTPUT_ROOT/log/prep.%j.out" \
        --error="$OUTPUT_ROOT/log/prep.%j.err" \
        "$SCRIPT_DIR/prepare_mch_validation_ma.sh"
)

gwfm_job=$(
    "$SBATCH" --parsable --job-name=mch_hg38_gwfm --partition="$PARTITION" \
        --nodes=1 --cpus-per-task=32 --mem=400G --time=3-00:00:00 \
        --dependency="afterok:$prep_job" \
        --output="$OUTPUT_ROOT/log/gwfm.%j.out" \
        --error="$OUTPUT_ROOT/log/gwfm.%j.err" \
        "$SCRIPT_DIR/run_mch_hg38_validation.sh"
)

submission="$OUTPUT_ROOT/run_metadata/submission.$(date +%Y%m%d_%H%M%S).tsv"
{
    printf 'stage\tjob_id\tpartition\tdependency\n'
    printf 'prepare_mch\t%s\t%s\t\n' "$prep_job" "$PARTITION"
    printf 'impute_and_gwfm\t%s\t%s\t%s\n' "$gwfm_job" "$PARTITION" "$prep_job"
} > "$submission"

echo "prepare=$prep_job gwfm=$gwfm_job"
echo "output_root=$OUTPUT_ROOT"
echo "submission=$submission"
