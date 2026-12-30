#!/usr/bin/env bash
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow}"
PARTITION="${SLURM_PARTITION:-cpu1}"
CPUS="${SLURM_CPUS:-4}"
MEMORY="${SLURM_MEMORY:-64G}"
TRAITS="rbc,hgb,hct,mcv,mch,mchc,rdw_cv,mrv,ret,plt,mpv,lym,mono,neut,eo,baso,irf,hlr,mscv,pdw"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"
LOG_DIR="$RUNS_ROOT/log/FOODIE260818/gm12878"
RESULTS_DIR="$RUNS_ROOT/results/FOODIE260818"
FULL_MANIFEST="$RUNS_ROOT/beds/FOODIE260818/manifest.tsv"
GM_MANIFEST="$LOG_DIR/manifest.GM12878.tsv"
STEMS=(
    FOODIE260818.GM12878.FOODIE.FPraw.hg38
    FOODIE260818.GM12878.FOODIE.FP50.hg38
    FOODIE260818.GM12878.FOODIE.NDRraw.hg38
)

mkdir -p "$LOG_DIR" "$RUNS_ROOT/collect"
awk -F '\t' 'NR == 1 || $2 == "GM12878"' "$FULL_MANIFEST" > "$GM_MANIFEST"
[[ "$(awk 'END {print NR}' "$GM_MANIFEST")" -eq 4 ]] || { echo "Invalid GM12878 manifest" >&2; exit 1; }

jobs=()
for stem in "${STEMS[@]}"; do
    safe_name="$(printf '%s' "$stem" | tr -c 'A-Za-z0-9' '_' | cut -c1-80)"
    job="$($SBATCH --parsable \
        --job-name="fd_h2_gm_${safe_name}" \
        --partition="$PARTITION" \
        --cpus-per-task="$CPUS" \
        --mem="$MEMORY" \
        --time=12:00:00 \
        --output="$LOG_DIR/h2.${safe_name}.%j.out" \
        --error="$LOG_DIR/h2.${safe_name}.%j.err" \
        --wrap="set -eu; cd '$PIPELINE_ROOT'; export PYTHONNOUSERSITE=1; export PYTHONPATH='$PIPELINE_ROOT:$PIPELINE_ROOT/.deps'; python3 runners/run_gwas_ldsc.py --global-config '$GLOBAL_CONFIG' --threads '$CPUS' --trait '$TRAITS' --stem '$stem' h2")"
    jobs+=("$job")
done

dependency="$(IFS=:; echo "${jobs[*]}")"
output="$RUNS_ROOT/collect/FOODIE260818_GM12878_20traits_enrichment.tsv"
collect_job="$($SBATCH --parsable \
    --job-name=fd_collect_gm12878 \
    --partition="$PARTITION" \
    --dependency="afterok:$dependency" \
    --cpus-per-task=1 \
    --mem=2G \
    --time=01:00:00 \
    --output="$LOG_DIR/collect.%j.out" \
    --error="$LOG_DIR/collect.%j.err" \
    --wrap="python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$RESULTS_DIR' --manifest '$GM_MANIFEST' --output '$output'")"

{
    printf 'stage\tjob_id\tstem\n'
    for index in "${!STEMS[@]}"; do
        printf 'h2\t%s\t%s\n' "${jobs[$index]}" "${STEMS[$index]}"
    done
    printf 'collect\t%s\tGM12878\n' "$collect_job"
} > "$LOG_DIR/submitted_jobs.tsv"
cat "$LOG_DIR/submitted_jobs.tsv"
