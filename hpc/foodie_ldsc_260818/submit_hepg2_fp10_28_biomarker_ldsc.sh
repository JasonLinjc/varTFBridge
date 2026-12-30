#!/usr/bin/env bash
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow}"
MUNGED_DIR="${MUNGED_DIR:-/__vartfbridge__/ldsc/gwas_munged_28_biomarkers_rmMHC_20260901}"
REPLICATE="FOODIE260818EXT10"
TARGET_CELL="HepG2"
RUN_TAG="${RUN_TAG:-hepg2_fp10_biomarker28_$(date +%Y%m%d_%H%M%S)}"
RUN_DIR="$RUNS_ROOT/resume/FOODIE260818EXT10_BIOMARKER28/$RUN_TAG"
RESULTS_DIR="$RUNS_ROOT/results/FOODIE260818EXT10_HepG2_28biomarkers"
OUTPUT="$RUNS_ROOT/collect/FOODIE260818EXT10_HepG2_28biomarkers_enrichment.tsv"
FULL_MANIFEST="$RUNS_ROOT/beds/$REPLICATE/manifest.tsv"
CELL_MANIFEST="$RUN_DIR/manifest.HepG2.FP10.tsv"
H2_TASKS="$RUN_DIR/tasks.h2.tsv"
PARTITION="${SLURM_PARTITION:-cpu1}"
H2_CONCURRENT="${SLURM_H2_CONCURRENT:-14}"

if ! command -v sbatch >/dev/null 2>&1 && [[ -x /__vartfbridge__/slurm/sbatch ]]; then
    export PATH="/__vartfbridge__/slurm:$PATH"
fi
command -v sbatch >/dev/null || { echo "sbatch unavailable" >&2; exit 1; }
[[ -s "$FULL_MANIFEST" ]] || { echo "Missing $FULL_MANIFEST" >&2; exit 1; }
[[ -x "$WORKFLOW_ROOT/run_external_h2_task.sh" ]] || { echo "Missing LDSC task runner" >&2; exit 1; }
mkdir -p "$RUN_DIR/log" "$RESULTS_DIR" "$(dirname "$OUTPUT")"

awk -F '\t' 'NR == 1 || ($1 == "HepG2" && $3 == "FP10")' \
    "$FULL_MANIFEST" > "$CELL_MANIFEST"
[[ "$(awk 'END {print NR}' "$CELL_MANIFEST")" -eq 2 ]] || {
    echo "Expected one HepG2 FP10 manifest row" >&2
    exit 1
}

trait_map=(
    Alanine_aminotransferase:alanine_aminotransferase
    Albumin:albumin
    Alkaline_phosphatase:alkaline_phosphatase
    Apolipoprotein_A:apolipoprotein_a
    Apolipoprotein_B:apolipoprotein_b
    Aspartate_aminotransferase:aspartate_aminotransferase
    C_reactive_protein:c_reactive_protein
    Calcium:calcium
    Cholesterol:cholesterol
    Creatinine:creatinine
    Cystatin_C:cystatin_c
    Direct_bilirubin:direct_bilirubin
    Gamma_glutamyltransferase:gamma_glutamyltransferase
    Glycated_haemoglobin_HbA1c:glycated_haemoglobin_hba1c
    High_density_lipoprotein:high_density_lipoprotein
    Low_density_lipoprotein:low_density_lipoprotein
    Oestradiol_female:oestradiol_female
    Phosphate:phosphate
    Rheumatoid_factor:rheumatoid_factor
    SHBG:shbg
    Testosterone_female:testosterone_female
    Testosterone_male:testosterone_male
    Total_bilirubin:total_bilirubin
    Total_protein:total_protein
    Triglycerides:triglycerides
    Urate:urate
    Urea:urea
    Vitamin_D:vitamin_d
)

IFS=$'\t' read -r cell cell_slug annotation stem rest < <(sed -n '2p' "$CELL_MANIFEST")
[[ "$cell" == "$TARGET_CELL" && "$annotation" == "FP10" ]] || {
    echo "Unexpected manifest row: $cell $annotation" >&2
    exit 1
}
annot_dir="$RUNS_ROOT/split_annot/$stem"
for chrom in $(seq 1 22); do
    [[ -s "$annot_dir/${stem}.${chrom}.l2.ldscore.gz" ]] || {
        echo "Missing LD score: $annot_dir/${stem}.${chrom}.l2.ldscore.gz" >&2
        exit 1
    }
done

printf 'task_id\tcell\tannotation\tstem\ttrait\tsumstats\texpected_result\n' > "$H2_TASKS"
h2_id=0
for pair in "${trait_map[@]}"; do
    trait="${pair##*:}"
    sumstats="$MUNGED_DIR/${trait}.sumstats.gz"
    expected="$RESULTS_DIR/${trait}_baseline_plus_${stem}_ldsc.results"
    [[ -s "$sumstats" ]] || { echo "Missing $sumstats" >&2; exit 1; }
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$h2_id" "$cell" "$annotation" "$stem" "$trait" "$sumstats" "$expected" >> "$H2_TASKS"
    h2_id=$((h2_id + 1))
done
[[ "$h2_id" -eq 28 ]] || { echo "Expected 28 LDSC tasks, found $h2_id" >&2; exit 1; }

export_common="WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RESULTS_DIR=$RESULTS_DIR"
h2_job=$(sbatch --parsable --job-name=fd_hg2_fp10_bio28 --partition="$PARTITION" \
    --cpus-per-task=4 --mem=80G --time=06:00:00 \
    --array="0-27%${H2_CONCURRENT}" \
    --export="ALL,$export_common,TASKS_TSV=$H2_TASKS" \
    --output="$RUN_DIR/log/h2.%A_%a.out" --error="$RUN_DIR/log/h2.%A_%a.err" \
    "$WORKFLOW_ROOT/run_external_h2_task.sh")

collect_job=$(sbatch --parsable --job-name=fd_hg2_fp10_bio28_collect --partition="$PARTITION" \
    --cpus-per-task=1 --mem=4G --time=01:00:00 --dependency="afterok:$h2_job" \
    --output="$RUN_DIR/log/collect.%j.out" --error="$RUN_DIR/log/collect.%j.err" \
    --wrap="set -eu; python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$RESULTS_DIR' --manifest '$CELL_MANIFEST' --output '$OUTPUT' --expected-rows 28")

{
    printf 'stage\tjob_id\ttasks\tpartition\tdependency\n'
    printf 'HepG2_FP10_biomarker_h2\t%s\t28\t%s\t\n' "$h2_job" "$PARTITION"
    printf 'collect\t%s\t1\t%s\t%s\n' "$collect_job" "$PARTITION" "$h2_job"
} > "$RUN_DIR/submission.tsv"

echo "HepG2_FP10_biomarker_h2=$h2_job collect=$collect_job"
echo "run_dir=$RUN_DIR"
echo "output=$OUTPUT"
