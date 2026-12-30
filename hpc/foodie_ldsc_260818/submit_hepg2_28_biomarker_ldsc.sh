#!/usr/bin/env bash
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow}"
LDSC_REF_ROOT="${LDSC_REF_ROOT:-/__vartfbridge__/references/public_data/LDSCore_file}"
SOURCE_DIR="${SOURCE_DIR:-/__vartfbridge__/references/project/ENCODE_CRE/regenie_output/blood_marker_inv/EUR_ancestry/GWAS}"
MUNGED_DIR="${MUNGED_DIR:-/__vartfbridge__/ldsc/gwas_munged_28_biomarkers_rmMHC_20260901}"
TARGET_CELL=HepG2
RUN_TAG="${RUN_TAG:-hepg2_biomarker28_$(date +%Y%m%d_%H%M%S)}"
RUN_DIR="$RUNS_ROOT/resume/FOODIE260818_BIOMARKER28/$RUN_TAG"
RESULTS_DIR="$RUNS_ROOT/results/FOODIE260818_HepG2_28biomarkers"
OUTPUT="$RUNS_ROOT/collect/FOODIE260818_HepG2_28biomarkers_enrichment.tsv"
FULL_MANIFEST="$RUNS_ROOT/beds/FOODIE260818/manifest.tsv"
CELL_MANIFEST="$RUN_DIR/manifest.HepG2.FP.tsv"
PREP_TASKS="$RUN_DIR/tasks.prep.tsv"
H2_TASKS="$RUN_DIR/tasks.h2.tsv"
HM3_MAP="$MUNGED_DIR/hm3_hg38_coordinate_alleles.tsv"
PARTITION="${SLURM_PARTITION:-cpu1}"
PREP_CONCURRENT="${SLURM_PREP_CONCURRENT:-4}"
H2_CONCURRENT="${SLURM_H2_CONCURRENT:-14}"

if ! command -v sbatch >/dev/null 2>&1 && [[ -x /__vartfbridge__/slurm/sbatch ]]; then
    export PATH="/__vartfbridge__/slurm:$PATH"
fi
command -v sbatch >/dev/null || { echo "sbatch unavailable" >&2; exit 1; }
[[ -s "$FULL_MANIFEST" ]] || { echo "Missing $FULL_MANIFEST" >&2; exit 1; }
[[ -x "$WORKFLOW_ROOT/build_hm3_hg38_coordinate_map.sh" ]] || { echo "Missing coordinate-map builder" >&2; exit 1; }
[[ -x "$WORKFLOW_ROOT/prepare_regenie_biomarker_sumstats.sh" ]] || { echo "Missing summary-statistics preparer" >&2; exit 1; }
[[ -x "$WORKFLOW_ROOT/run_external_h2_task.sh" ]] || { echo "Missing LDSC task runner" >&2; exit 1; }
mkdir -p "$RUN_DIR/log" "$RESULTS_DIR" "$MUNGED_DIR" "$(dirname "$OUTPUT")"

awk -F '\t' 'NR == 1 || ($2 == "HepG2" && ($3 == "FPraw" || $3 == "FP50"))' \
    "$FULL_MANIFEST" > "$CELL_MANIFEST"
[[ "$(awk 'END {print NR}' "$CELL_MANIFEST")" -eq 3 ]] || {
    echo "Expected HepG2 FPraw and FP50 manifest rows" >&2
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

printf 'task_id\ttrait\tsource_file\toutput_file\n' > "$PREP_TASKS"
prep_id=0
for pair in "${trait_map[@]}"; do
    source_name="${pair%%:*}"
    trait="${pair##*:}"
    source_file="$SOURCE_DIR/${source_name}_INV.GWAS_common_EU_INV_result.2026-03-20.txt"
    output_file="$MUNGED_DIR/${trait}.sumstats.gz"
    [[ -s "$source_file" ]] || { echo "Missing $source_file" >&2; exit 1; }
    printf '%s\t%s\t%s\t%s\n' "$prep_id" "$trait" "$source_file" "$output_file" >> "$PREP_TASKS"
    prep_id=$((prep_id + 1))
done
[[ "$prep_id" -eq 28 ]] || { echo "Expected 28 preprocessing tasks" >&2; exit 1; }

printf 'task_id\tcell\tannotation\tstem\ttrait\tsumstats\texpected_result\n' > "$H2_TASKS"
h2_id=0
while IFS=$'\t' read -r cell cell_slug annotation stem rest; do
    [[ "$cell" == "$TARGET_CELL" ]] || continue
    annot_dir="$RUNS_ROOT/split_annot/$stem"
    for chrom in $(seq 1 22); do
        [[ -s "$annot_dir/${stem}.${chrom}.l2.ldscore.gz" ]] || {
            echo "Missing LD score: $annot_dir/${stem}.${chrom}.l2.ldscore.gz" >&2
            exit 1
        }
    done
    for pair in "${trait_map[@]}"; do
        trait="${pair##*:}"
        sumstats="$MUNGED_DIR/${trait}.sumstats.gz"
        expected="$RESULTS_DIR/${trait}_baseline_plus_${stem}_ldsc.results"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$h2_id" "$cell" "$annotation" "$stem" "$trait" "$sumstats" "$expected" >> "$H2_TASKS"
        h2_id=$((h2_id + 1))
    done
done < <(tail -n +2 "$CELL_MANIFEST")
[[ "$h2_id" -eq 56 ]] || { echo "Expected 56 LDSC tasks, found $h2_id" >&2; exit 1; }

map_job=$(sbatch --parsable --job-name=fd_bio28_map --partition="$PARTITION" \
    --cpus-per-task=1 --mem=8G --time=01:00:00 \
    --output="$RUN_DIR/log/map.%j.out" --error="$RUN_DIR/log/map.%j.err" \
    "$WORKFLOW_ROOT/build_hm3_hg38_coordinate_map.sh" "$LDSC_REF_ROOT" "$HM3_MAP")

prep_job=$(sbatch --parsable --job-name=fd_bio28_prep --partition="$PARTITION" \
    --cpus-per-task=4 --mem=16G --time=12:00:00 \
    --array="0-27%${PREP_CONCURRENT}" --dependency="afterok:$map_job" \
    --output="$RUN_DIR/log/prep.%A_%a.out" --error="$RUN_DIR/log/prep.%A_%a.err" \
    "$WORKFLOW_ROOT/prepare_regenie_biomarker_sumstats.sh" "$PREP_TASKS" "$HM3_MAP")

export_common="WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RESULTS_DIR=$RESULTS_DIR"
h2_job=$(sbatch --parsable --job-name=fd_hepg2_bio28 --partition="$PARTITION" \
    --cpus-per-task=4 --mem=80G --time=06:00:00 \
    --array="0-55%${H2_CONCURRENT}" --dependency="afterok:$prep_job" \
    --export="ALL,$export_common,TASKS_TSV=$H2_TASKS" \
    --output="$RUN_DIR/log/h2.%A_%a.out" --error="$RUN_DIR/log/h2.%A_%a.err" \
    "$WORKFLOW_ROOT/run_external_h2_task.sh")

collect_job=$(sbatch --parsable --job-name=fd_hepg2_bio28_collect --partition="$PARTITION" \
    --cpus-per-task=1 --mem=4G --time=01:00:00 --dependency="afterok:$h2_job" \
    --output="$RUN_DIR/log/collect.%j.out" --error="$RUN_DIR/log/collect.%j.err" \
    --wrap="set -eu; python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$RESULTS_DIR' --manifest '$CELL_MANIFEST' --output '$OUTPUT' --expected-rows 56")

{
    printf 'stage\tjob_id\ttasks\tpartition\tdependency\n'
    printf 'hm3_map\t%s\t1\t%s\t\n' "$map_job" "$PARTITION"
    printf 'biomarker_prep\t%s\t28\t%s\t%s\n' "$prep_job" "$PARTITION" "$map_job"
    printf 'HepG2_biomarker_h2\t%s\t56\t%s\t%s\n' "$h2_job" "$PARTITION" "$prep_job"
    printf 'collect\t%s\t1\t%s\t%s\n' "$collect_job" "$PARTITION" "$h2_job"
} > "$RUN_DIR/submission.tsv"

echo "map=$map_job prep=$prep_job HepG2_biomarker_h2=$h2_job collect=$collect_job"
echo "run_dir=$RUN_DIR"
echo "output=$OUTPUT"
