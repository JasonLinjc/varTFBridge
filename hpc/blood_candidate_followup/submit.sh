#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_ROOT=$(cd "$SCRIPT_DIR/../.." && pwd)
OUTPUT_ROOT="${OUTPUT_ROOT:-/__vartfbridge__/work/blood_candidate_raw_gwfm_20260906}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"
PARTITION="${SLURM_PARTITION:-cpu1,cpu2}"
PREP_CONCURRENT="${PREP_CONCURRENT:-16}"
METHOD_CONCURRENT="${METHOD_CONCURRENT:-16}"
GWFM_CONCURRENT="${GWFM_CONCURRENT:-8}"
COMMON="$REPO_ROOT/hpc/biochemical_finemap_compare_28"
GCTB_WORKFLOW="$REPO_ROOT/hpc/biochemical_gwfm_28"
PANEL="$SCRIPT_DIR/panel.tsv"
TRAITS="$REPO_ROOT/hpc/blood_finemap_compare_29/traits_29.tsv"
[[ -s "$PANEL" && -s "$TRAITS" ]] || { echo 'Missing panel/traits' >&2; exit 1; }
mkdir -p "$OUTPUT_ROOT/log" "$OUTPUT_ROOT/run_metadata" "$OUTPUT_ROOT/status"
[[ ! -s "$OUTPUT_ROOT/run_metadata/submission.tsv" ]] || {
    echo "Submission already exists; inspect recorded jobs before a recovery submission" >&2
    exit 1
}

reference=$(
    "$SBATCH" --parsable --job-name=blood13_reference --partition="$PARTITION" \
        --cpus-per-task=2 --mem=16G --time=04:00:00 \
        --output="$OUTPUT_ROOT/log/reference.%j.out" --error="$OUTPUT_ROOT/log/reference.%j.err" \
        --wrap="python3 '$SCRIPT_DIR/prepare.py' reference --output-root '$OUTPUT_ROOT' --panel '$PANEL' --traits '$TRAITS'"
)
prep=$(
    "$SBATCH" --parsable --job-name=blood29_raw_prepare --partition="$PARTITION" \
        --cpus-per-task=2 --mem=32G --time=12:00:00 --array="0-28%$PREP_CONCURRENT" \
        --dependency="afterok:$reference" \
        --output="$OUTPUT_ROOT/log/prepare.%A_%a.out" --error="$OUTPUT_ROOT/log/prepare.%A_%a.err" \
        "$SCRIPT_DIR/prepare_task.sh" "$SCRIPT_DIR" "$OUTPUT_ROOT"
)
gwfm=$(
    "$SBATCH" --parsable --job-name=blood29_raw_gwfm --partition="$PARTITION" \
        --nodes=1 --cpus-per-task=32 --mem=400G --time=3-00:00:00 --array="0-28%$GWFM_CONCURRENT" \
        --dependency="aftercorr:$prep" \
        --output="$OUTPUT_ROOT/log/gwfm.%A_%a.out" --error="$OUTPUT_ROOT/log/gwfm.%A_%a.err" \
        "$GCTB_WORKFLOW/run_gwfm_task.sh" "$OUTPUT_ROOT/run_metadata/traits_29.tsv" "$OUTPUT_ROOT"
)
dispatch=$(
    "$SBATCH" --parsable --job-name=blood13_dispatch --partition="$PARTITION" \
        --cpus-per-task=1 --mem=4G --time=01:00:00 --dependency="afterok:$prep" \
        --output="$OUTPUT_ROOT/log/dispatch.%j.out" --error="$OUTPUT_ROOT/log/dispatch.%j.err" \
        "$SCRIPT_DIR/dispatch.sh" "$SCRIPT_DIR" "$OUTPUT_ROOT" "$gwfm" "$METHOD_CONCURRENT"
)
status=$(
    "$SBATCH" --parsable --job-name=blood29_raw_status --partition="$PARTITION" \
        --cpus-per-task=1 --mem=4G --time=01:00:00 --dependency="afterany:$gwfm" \
        --output="$OUTPUT_ROOT/log/status.%j.out" --error="$OUTPUT_ROOT/log/status.%j.err" \
        --wrap="python3 '$GCTB_WORKFLOW/collect_status.py' --traits '$OUTPUT_ROOT/run_metadata/traits_29.tsv' --output-root '$OUTPUT_ROOT' --output '$OUTPUT_ROOT/run_metadata/gctb_status.tsv'"
)
printf 'stage\tjob_id\nreference\t%s\nprepare_29\t%s\ngctb_29\t%s\ndispatch_candidates\t%s\ngctb_status\t%s\n' \
    "$reference" "$prep" "$gwfm" "$dispatch" "$status" > "$OUTPUT_ROOT/run_metadata/submission.tsv"
cat "$OUTPUT_ROOT/run_metadata/submission.tsv"
