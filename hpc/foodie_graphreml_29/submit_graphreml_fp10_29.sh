#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:-/__vartfbridge__/ldsc/FOODIE_graphREML_FP10_29traits_260901}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-$WORK_ROOT/workflow}"
GRAPHLD_ROOT="${GRAPHLD_ROOT:-/__vartfbridge__/shared/software/graphld}"
PREPARED_SUMSTATS_DIR="${PREPARED_SUMSTATS_DIR:-/__vartfbridge__/ldsc/FOODIE_graphREML_29traits_260820/sumstats}"
LDSC_RESULTS_ROOT="${LDSC_RESULTS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc/results}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"
CPUS="${SLURM_CPUS:-8}"
MEMORY="${SLURM_MEMORY:-80G}"
TIME_LIMIT="${SLURM_TIME:-24:00:00}"
MAX_CONCURRENT="${SLURM_MAX_CONCURRENT:-8}"
TRAITS_FILE="$WORKFLOW_ROOT/traits_29.tsv"
ANNOTATIONS_FILE="$WORKFLOW_ROOT/annotations_fp10.tsv"
INTERCEPTS_FILE="$WORK_ROOT/intercepts.tsv"

for file in traits_29.tsv annotations_fp10.tsv run_graphreml_fp10_29_task.sh collect_graphreml_fp10_29.py; do
    [[ -s "$WORKFLOW_ROOT/$file" ]] || { echo "Missing $WORKFLOW_ROOT/$file" >&2; exit 1; }
done
[[ "$(awk 'END {print NR - 1}' "$TRAITS_FILE")" -eq 29 ]] || {
    echo "traits_29.tsv must contain exactly 29 traits" >&2
    exit 1
}
[[ "$(awk 'END {print NR - 1}' "$ANNOTATIONS_FILE")" -eq 2 ]] || {
    echo "annotations_fp10.tsv must contain K562 and GM12878" >&2
    exit 1
}
mkdir -p "$WORK_ROOT/annotations" "$WORK_ROOT/collect" "$WORK_ROOT/log" \
    "$WORK_ROOT/results" "$WORK_ROOT/sumstats"

while IFS=$'\t' read -r trait source_name unused_intercept; do
    [[ "$trait" == trait ]] && continue
    source_sumstats="$PREPARED_SUMSTATS_DIR/$trait.sumstats"
    [[ -s "$source_sumstats" ]] || { echo "Missing $source_sumstats" >&2; exit 1; }
    [[ "$(sed -n '1p' "$source_sumstats")" == $'SNP\tA1\tA2\tZ\tN' ]] || {
        echo "Unexpected header in $source_sumstats" >&2
        exit 1
    }
    ln -sfn "$source_sumstats" "$WORK_ROOT/sumstats/$trait.sumstats"
done < "$TRAITS_FILE"

printf 'cell\ttrait\tintercept\tldsc_log\n' > "$INTERCEPTS_FILE"
while IFS=$'\t' read -r cell annotation bed_source bed_name; do
    [[ "$cell" == cell ]] && continue
    [[ -s "$bed_source" ]] || { echo "Missing BED: $bed_source" >&2; exit 1; }
    annot_dir="$WORK_ROOT/annotations/$annotation"
    mkdir -p "$annot_dir"
    for baseline in "$GRAPHLD_ROOT"/data/annot/baselineLD.*.annot; do
        ln -sfn "$baseline" "$annot_dir/$(basename "$baseline")"
    done
    ln -sfn "$bed_source" "$annot_dir/$bed_name"

    results_dir="$LDSC_RESULTS_ROOT/FOODIE260818EXT1020_${cell}_29traits_N408112"
    stem="FOODIE260818EXT1020.${cell}.FOODIE.FP10.hg38"
    while IFS=$'\t' read -r trait source_name unused_intercept; do
        [[ "$trait" == trait ]] && continue
        ldsc_log="$results_dir/${trait}_baseline_plus_${stem}_ldsc.log"
        [[ -s "$ldsc_log" ]] || { echo "Missing matched S-LDSC log: $ldsc_log" >&2; exit 1; }
        intercept="$(grep 'Intercept:' "$ldsc_log" | tail -n 1 | sed -E 's/.*Intercept: ([^ ]+).*/\1/')"
        [[ "$intercept" =~ ^[0-9]+([.][0-9]+)?$ ]] || {
            echo "Invalid intercept for $cell $trait: $intercept" >&2
            exit 1
        }
        printf '%s\t%s\t%s\t%s\n' "$cell" "$trait" "$intercept" "$ldsc_log" >> "$INTERCEPTS_FILE"
    done < "$TRAITS_FILE"
done < "$ANNOTATIONS_FILE"
[[ "$(awk 'END {print NR - 1}' "$INTERCEPTS_FILE")" -eq 58 ]] || {
    echo "Expected 58 matched FP10 intercept rows" >&2
    exit 1
}

submit_cell() {
    local cell="$1"
    local partition="$2"
    $SBATCH --parsable \
        --job-name="gr29_fp10_${cell,,}" \
        --partition="$partition" \
        --array="0-28%${MAX_CONCURRENT}" \
        --cpus-per-task="$CPUS" \
        --mem="$MEMORY" \
        --time="$TIME_LIMIT" \
        --output="$WORK_ROOT/log/${cell}.%A_%a.out" \
        --error="$WORK_ROOT/log/${cell}.%A_%a.err" \
        --export="ALL,WORK_ROOT=$WORK_ROOT,WORKFLOW_ROOT=$WORKFLOW_ROOT,GRAPHLD_ROOT=$GRAPHLD_ROOT,CELL=$cell,TRAITS_FILE=$TRAITS_FILE,ANNOTATIONS_FILE=$ANNOTATIONS_FILE,INTERCEPTS_FILE=$INTERCEPTS_FILE" \
        "$WORKFLOW_ROOT/run_graphreml_fp10_29_task.sh"
}

k562_job="$(submit_cell K562 cpu1)"
gm12878_job="$(submit_cell GM12878 cpu2)"
collect_job="$($SBATCH --parsable \
    --job-name=gr29_fp10_collect \
    --partition=cpu1 \
    --dependency="afterany:$k562_job:$gm12878_job" \
    --cpus-per-task=1 \
    --mem=4G \
    --time=01:00:00 \
    --output="$WORK_ROOT/log/collect.%j.out" \
    --error="$WORK_ROOT/log/collect.%j.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT,WORKFLOW_ROOT=$WORKFLOW_ROOT,ANNOTATIONS_FILE=$ANNOTATIONS_FILE,INTERCEPTS_FILE=$INTERCEPTS_FILE" \
    --wrap="'$GRAPHLD_ROOT/../Miniconda3/envs/suitesparse/bin/python' '$WORKFLOW_ROOT/collect_graphreml_fp10_29.py'")"

cat > "$WORK_ROOT/submission.tsv" <<EOF
stage	job_id	tasks	partition	dependency
K562_FP10_graphreml	$k562_job	29	cpu1
GM12878_FP10_graphreml	$gm12878_job	29	cpu2
collect	$collect_job	1	cpu1	$k562_job:$gm12878_job
EOF
cat "$WORK_ROOT/submission.tsv"
