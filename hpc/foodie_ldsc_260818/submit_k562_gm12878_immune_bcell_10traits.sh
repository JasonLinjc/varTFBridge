#!/usr/bin/env bash
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow}"
IMMUNE_SUMSTATS_DIR="${IMMUNE_SUMSTATS_DIR:-/__vartfbridge__/ldsc/gwas_munged_all_traits_rmMHC_20250423}"
CANCER_SUMSTATS_DIR="${CANCER_SUMSTATS_DIR:-/__vartfbridge__/shared/GWAS_summary_download/ZJX/gwas_munged_blood_cancer_deMHC}"
RUN_TAG="${RUN_TAG:-immune_bcell_10_$(date +%Y%m%d_%H%M%S)}"
RUN_DIR="$RUNS_ROOT/resume/FOODIE260818_IMMUNE_BCELL/$RUN_TAG"
RESULTS_DIR="$RUNS_ROOT/results/FOODIE260818_K562_GM12878_FPraw_immune_bcell_10traits"
OUTPUT="$RUNS_ROOT/collect/FOODIE260818_K562_GM12878_FPraw_immune_bcell_10traits_enrichment.tsv"
FULL_MANIFEST="$RUNS_ROOT/beds/FOODIE260818/manifest.tsv"
MANIFEST="$RUN_DIR/manifest.K562_GM12878.FPraw.tsv"
TASKS_TSV="$RUN_DIR/tasks.K562_GM12878.immune_bcell.tsv"
CPUS="${SLURM_CPUS:-4}"
MEMORY="${SLURM_MEMORY:-80G}"
TIME_LIMIT="${SLURM_TIME:-08:00:00}"
MAX_CONCURRENT="${SLURM_MAX_CONCURRENT:-10}"

if ! command -v sbatch >/dev/null 2>&1 && [[ -x /__vartfbridge__/slurm/sbatch ]]; then
    export PATH="/__vartfbridge__/slurm:$PATH"
fi
command -v sbatch >/dev/null || { echo "sbatch unavailable" >&2; exit 1; }
[[ -s "$FULL_MANIFEST" ]] || { echo "Missing manifest: $FULL_MANIFEST" >&2; exit 1; }
[[ -x "$WORKFLOW_ROOT/run_external_h2_task.sh" ]] || { echo "Missing task runner" >&2; exit 1; }
mkdir -p "$RUN_DIR/log" "$RESULTS_DIR" "$(dirname "$OUTPUT")"

head -n 1 "$FULL_MANIFEST" > "$MANIFEST"
for target_cell in K562 GM12878; do
    awk -F '\t' -v cell="$target_cell" 'NR > 1 && $2 == cell && $3 == "FPraw"' \
        "$FULL_MANIFEST" >> "$MANIFEST"
done
[[ "$(awk 'END {print NR}' "$MANIFEST")" -eq 3 ]] || {
    echo "Expected K562 and GM12878 FPraw manifest rows" >&2
    exit 1
}

traits=(
    "rheumatoid_arthritis|$IMMUNE_SUMSTATS_DIR/Rheumatoid_arthritis_deMHC.gwas_munged.all.sumstats.gz"
    "crohn_disease|$IMMUNE_SUMSTATS_DIR/Crohn_disease_deMHC.gwas_munged.all.sumstats.gz"
    "inflammatory_bowel_disease|$IMMUNE_SUMSTATS_DIR/Inflammatory_bowel_disease_deMHC.gwas_munged.all.sumstats.gz"
    "ulcerative_colitis|$IMMUNE_SUMSTATS_DIR/Ulcerative_colitis_deMHC.gwas_munged.all.sumstats.gz"
    "vitiligo|$IMMUNE_SUMSTATS_DIR/Vitiligo_deMHC.gwas_munged.all.sumstats.gz"
    "chronic_lymphocytic_leukemia|$CANCER_SUMSTATS_DIR/Chronic_lymphocytic_leukemia_deMHC.gwas_munged.all.sumstats.gz"
    "diffuse_large_b_cell_lymphoma|$CANCER_SUMSTATS_DIR/Diffuse_large_B-cell_lymphoma_deMHC.gwas_munged.all.sumstats.gz"
    "follicular_lymphoma|$CANCER_SUMSTATS_DIR/Follicular_lymphoma_deMHC.gwas_munged.all.sumstats.gz"
    "non_hodgkins_lymphoma|$CANCER_SUMSTATS_DIR/non-Hodgkins_lymphoma_deMHC.gwas_munged.all.sumstats.gz"
    "multiple_myeloma|$CANCER_SUMSTATS_DIR/Multiple_myeloma_deMHC.gwas_munged.all.sumstats.gz"
)

printf 'task_id\tcell\tannotation\tstem\ttrait\tsumstats\texpected_result\n' > "$TASKS_TSV"
task_id=0
while IFS=$'\t' read -r cell cell_slug annotation stem rest; do
    annot_dir="$RUNS_ROOT/split_annot/$stem"
    for chrom in $(seq 1 22); do
        [[ -s "$annot_dir/${stem}.${chrom}.l2.ldscore.gz" ]] || {
            echo "Missing LD score: $annot_dir/${stem}.${chrom}.l2.ldscore.gz" >&2
            exit 1
        }
    done
    for item in "${traits[@]}"; do
        trait="${item%%|*}"
        sumstats="${item#*|}"
        [[ -s "$sumstats" ]] || { echo "Missing $sumstats" >&2; exit 1; }
        expected="$RESULTS_DIR/${trait}_baseline_plus_${stem}_ldsc.results"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$task_id" "$cell" "$annotation" "$stem" "$trait" "$sumstats" "$expected" >> "$TASKS_TSV"
        task_id=$((task_id + 1))
    done
done < <(tail -n +2 "$MANIFEST")
[[ "$task_id" -eq 20 ]] || { echo "Expected 20 tasks, found $task_id" >&2; exit 1; }

export_common="WORKFLOW_ROOT=$WORKFLOW_ROOT,PIPELINE_ROOT=$PIPELINE_ROOT,GLOBAL_CONFIG=$GLOBAL_CONFIG,RESULTS_DIR=$RESULTS_DIR,TASKS_TSV=$TASKS_TSV"
k562_job="$(sbatch --parsable --job-name=fd_k562_ib10 --partition=cpu1 \
    --cpus-per-task="$CPUS" --mem="$MEMORY" --time="$TIME_LIMIT" \
    --array="0-9%${MAX_CONCURRENT}" --export="ALL,$export_common" \
    --output="$RUN_DIR/log/k562.h2.%A_%a.out" --error="$RUN_DIR/log/k562.h2.%A_%a.err" \
    "$WORKFLOW_ROOT/run_external_h2_task.sh")"

gm_job="$(sbatch --parsable --job-name=fd_gm_ib10 --partition=cpu2 \
    --cpus-per-task="$CPUS" --mem="$MEMORY" --time="$TIME_LIMIT" \
    --array="10-19%${MAX_CONCURRENT}" --export="ALL,$export_common" \
    --output="$RUN_DIR/log/gm12878.h2.%A_%a.out" --error="$RUN_DIR/log/gm12878.h2.%A_%a.err" \
    "$WORKFLOW_ROOT/run_external_h2_task.sh")"

collect_job="$(sbatch --parsable --job-name=fd_ib10_collect --partition=cpu1 \
    --cpus-per-task=1 --mem=4G --time=01:00:00 \
    --dependency="afterok:$k562_job:$gm_job" \
    --output="$RUN_DIR/log/collect.%j.out" --error="$RUN_DIR/log/collect.%j.err" \
    --wrap="set -eu; python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$RESULTS_DIR' --manifest '$MANIFEST' --output '$OUTPUT' --expected-rows 20")"

{
    printf 'stage\tjob_id\ttasks\tpartition\n'
    printf 'K562_h2\t%s\t10\tcpu1\n' "$k562_job"
    printf 'GM12878_h2\t%s\t10\tcpu2\n' "$gm_job"
    printf 'collect\t%s\t1\tcpu1\n' "$collect_job"
} > "$RUN_DIR/submission.tsv"

echo "K562_h2=$k562_job GM12878_h2=$gm_job collect=$collect_job"
echo "run_dir=$RUN_DIR"
echo "output=$OUTPUT"
