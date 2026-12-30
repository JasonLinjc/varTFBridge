#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:-/__vartfbridge__/ldsc/FOODIE_graphREML_HepG2_FP10_29traits_260902}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-$WORK_ROOT/workflow}"
GRAPHLD_ROOT="${GRAPHLD_ROOT:-/__vartfbridge__/shared/software/graphld}"
PREPARED_SUMSTATS_DIR="${PREPARED_SUMSTATS_DIR:-/__vartfbridge__/ldsc/FOODIE_graphREML_29traits_260820/sumstats}"
LDSC_RESULTS_DIR="${LDSC_RESULTS_DIR:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc/results/FOODIE260818EXT10_HepG2_29traits_N408112}"
LDSC_STEM="${LDSC_STEM:-FOODIE260818EXT10.HepG2.FOODIE.FP10.hg38}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"
PARTITION="${SLURM_PARTITION:-cpu1}"
CPUS="${SLURM_CPUS:-8}"
MEMORY="${SLURM_MEMORY:-80G}"
TIME_LIMIT="${SLURM_TIME:-24:00:00}"
MAX_CONCURRENT="${SLURM_MAX_CONCURRENT:-8}"
TRAITS_FILE="$WORKFLOW_ROOT/traits_29.tsv"
ANNOTATIONS_FILE="$WORKFLOW_ROOT/annotations_hepg2_fp10.tsv"
INTERCEPTS_FILE="$WORK_ROOT/intercepts.tsv"

for file in traits_29.tsv annotations_hepg2_fp10.tsv run_graphreml_fp10_29_task.sh collect_graphreml_hepg2_fp10_29.py; do
    [[ -s "$WORKFLOW_ROOT/$file" ]] || { echo "Missing $WORKFLOW_ROOT/$file" >&2; exit 1; }
done
[[ "$(awk 'END {print NR - 1}' "$TRAITS_FILE")" -eq 29 ]] || {
    echo "traits_29.tsv must contain exactly 29 traits" >&2
    exit 1
}
[[ "$(awk 'END {print NR - 1}' "$ANNOTATIONS_FILE")" -eq 1 ]] || {
    echo "annotations_hepg2_fp10.tsv must contain exactly one HepG2 row" >&2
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

IFS=$'\t' read -r cell annotation bed_source bed_name < <(sed -n '2p' "$ANNOTATIONS_FILE")
[[ "$cell" == "HepG2" ]] || { echo "Unexpected cell: $cell" >&2; exit 1; }
[[ -s "$bed_source" ]] || { echo "Missing BED: $bed_source" >&2; exit 1; }
annot_dir="$WORK_ROOT/annotations/$annotation"
mkdir -p "$annot_dir"
for baseline in "$GRAPHLD_ROOT"/data/annot/baselineLD.*.annot; do
    ln -sfn "$baseline" "$annot_dir/$(basename "$baseline")"
done
ln -sfn "$bed_source" "$annot_dir/$bed_name"

printf 'cell\ttrait\tintercept\tldsc_log\n' > "$INTERCEPTS_FILE"
while IFS=$'\t' read -r trait source_name unused_intercept; do
    [[ "$trait" == trait ]] && continue
    ldsc_log="$LDSC_RESULTS_DIR/${trait}_baseline_plus_${LDSC_STEM}_ldsc.log"
    [[ -s "$ldsc_log" ]] || { echo "Missing matched S-LDSC log: $ldsc_log" >&2; exit 1; }
    intercept="$(grep 'Intercept:' "$ldsc_log" | tail -n 1 | sed -E 's/.*Intercept: ([^ ]+).*/\1/')"
    [[ "$intercept" =~ ^[0-9]+([.][0-9]+)?$ ]] || {
        echo "Invalid intercept for $cell $trait: $intercept" >&2
        exit 1
    }
    printf '%s\t%s\t%s\t%s\n' "$cell" "$trait" "$intercept" "$ldsc_log" >> "$INTERCEPTS_FILE"
done < "$TRAITS_FILE"
[[ "$(awk 'END {print NR - 1}' "$INTERCEPTS_FILE")" -eq 29 ]] || {
    echo "Expected 29 matched HepG2 FP10 intercept rows" >&2
    exit 1
}

graphreml_job="$($SBATCH --parsable \
    --job-name=gr29_fp10_hepg2 \
    --partition="$PARTITION" \
    --array="0-28%${MAX_CONCURRENT}" \
    --cpus-per-task="$CPUS" \
    --mem="$MEMORY" \
    --time="$TIME_LIMIT" \
    --output="$WORK_ROOT/log/HepG2.%A_%a.out" \
    --error="$WORK_ROOT/log/HepG2.%A_%a.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT,WORKFLOW_ROOT=$WORKFLOW_ROOT,GRAPHLD_ROOT=$GRAPHLD_ROOT,CELL=HepG2,TRAITS_FILE=$TRAITS_FILE,ANNOTATIONS_FILE=$ANNOTATIONS_FILE,INTERCEPTS_FILE=$INTERCEPTS_FILE" \
    "$WORKFLOW_ROOT/run_graphreml_fp10_29_task.sh")"

collect_job="$($SBATCH --parsable \
    --job-name=gr29_fp10_hepg2_collect \
    --partition="$PARTITION" \
    --dependency="afterany:$graphreml_job" \
    --cpus-per-task=1 \
    --mem=4G \
    --time=01:00:00 \
    --output="$WORK_ROOT/log/collect.%j.out" \
    --error="$WORK_ROOT/log/collect.%j.err" \
    --export="ALL,WORK_ROOT=$WORK_ROOT,WORKFLOW_ROOT=$WORKFLOW_ROOT,ANNOTATIONS_FILE=$ANNOTATIONS_FILE,INTERCEPTS_FILE=$INTERCEPTS_FILE" \
    --wrap="'$GRAPHLD_ROOT/../Miniconda3/envs/suitesparse/bin/python' '$WORKFLOW_ROOT/collect_graphreml_hepg2_fp10_29.py'")"

cat > "$WORK_ROOT/submission.tsv" <<EOF
stage	job_id	tasks	partition	dependency
HepG2_FP10_graphreml	$graphreml_job	29	$PARTITION
collect	$collect_job	1	$PARTITION	$graphreml_job
EOF
cat "$WORK_ROOT/submission.tsv"
