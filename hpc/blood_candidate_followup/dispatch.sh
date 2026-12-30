#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$1
OUTPUT_ROOT=$2
GWFM_JOB=$3
METHOD_CONCURRENT=$4
REPO_ROOT=$(cd "$SCRIPT_DIR/../.." && pwd)
COMMON="$REPO_ROOT/hpc/biochemical_finemap_compare_28"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"
MANIFEST="$OUTPUT_ROOT/run_metadata/candidate_loci.tsv"
python3 "$COMMON/combine_loci.py" --traits "$OUTPUT_ROOT/run_metadata/traits_29.tsv" \
    --output-root "$OUTPUT_ROOT" --output "$MANIFEST"
# Retain the full prespecified windows. Oversized loci fail visibly rather
# than being dropped from a top-three or variant-count benchmark selector.
MAX_VARIANTS=30000 METHOD_CONCURRENT="$METHOD_CONCURRENT" LOCUS_MANIFEST="$MANIFEST" \
    OUTPUT_ROOT="$OUTPUT_ROOT" bash "$REPO_ROOT/hpc/blood_finemap_compare_29/submit_methods.sh"
METHOD_JOB=$(awk -F '\t' '$1=="susie_and_finemap" {print $2}' "$(ls -t "$OUTPUT_ROOT"/run_metadata/method_submission.*.tsv | head -1)")
COLLECT=$(
    "$SBATCH" --parsable --job-name=blood13_three_method_collect --partition=cpu1,cpu2 \
        --cpus-per-task=2 --mem=48G --time=12:00:00 --dependency="afterany:$METHOD_JOB:$GWFM_JOB" \
        --output="$OUTPUT_ROOT/log/three_method.%j.out" --error="$OUTPUT_ROOT/log/three_method.%j.err" \
        --wrap="python3 '$COMMON/collect_compare.py' --manifest '$MANIFEST' --output-root '$OUTPUT_ROOT' --gctb-root '$OUTPUT_ROOT' --output-dir '$OUTPUT_ROOT/comparison_three_method'"
)
printf 'three_method_collect\t%s\n' "$COLLECT" >> "$OUTPUT_ROOT/run_metadata/submission.tsv"
