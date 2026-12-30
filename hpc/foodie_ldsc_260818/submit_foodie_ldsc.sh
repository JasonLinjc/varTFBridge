#!/usr/bin/env bash
set -euo pipefail

MODE="${1:-}"
if [[ "$MODE" != smoke && "$MODE" != full ]]; then
    echo "Usage: $0 smoke|full" >&2
    exit 2
fi

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow}"
REPLICATE="${LDSC_REPLICATE:-FOODIE260818}"
BEDS_DIR="$RUNS_ROOT/beds/$REPLICATE"
RESULTS_DIR="$RUNS_ROOT/results/$REPLICATE"
LOG_DIR="$RUNS_ROOT/log/$REPLICATE/$MODE"
MANIFEST="$BEDS_DIR/manifest.tsv"
ALL_TRAITS="rbc,hgb,hct,mcv,mch,mchc,rdw_cv,mrv,ret,plt,mpv,lym,mono,neut,eo,baso,irf,hlr,mscv,pdw"
if [[ "$MODE" == smoke ]]; then
    TRAITS="mono"
else
    TRAITS="$ALL_TRAITS"
fi
PARTITION="${SLURM_PARTITION:-cpu1}"
CPUS="${SLURM_CPUS:-4}"
ANNOT_MEMORY="${SLURM_ANNOT_MEMORY:-32G}"
H2_MEMORY="${SLURM_H2_MEMORY:-64G}"

if ! command -v sbatch >/dev/null 2>&1 && [[ -x /__vartfbridge__/slurm/sbatch ]]; then
    export PATH="/__vartfbridge__/slurm:$PATH"
fi
command -v sbatch >/dev/null || { echo "sbatch is not available" >&2; exit 1; }

mkdir -p "$LOG_DIR" "$RESULTS_DIR"
[[ -f "$MANIFEST" ]] || { echo "Missing manifest: $MANIFEST" >&2; exit 1; }

mapfile -t stems < <(
    awk -F '\t' -v mode="$MODE" '
        NR > 1 && (mode == "full" || $2 == "K562") {print $4}
    ' "$MANIFEST"
)
if [[ ${#stems[@]} -eq 0 ]]; then
    echo "No annotation stems selected for $MODE" >&2
    exit 1
fi

submit_runner_job() {
    local stage=$1
    local stem=$2
    local dependency=${3:-}
    local safe_name
    safe_name="$(printf '%s' "$stem" | tr -c 'A-Za-z0-9' '_' | cut -c1-80)"
    local dependency_args=()
    if [[ -n "$dependency" ]]; then
        dependency_args=(--dependency="afterok:$dependency")
    fi
    local time_limit="12:00:00"
    local memory="$ANNOT_MEMORY"
    local runner_args="--stem $stem annot-l2"
    if [[ "$stage" == h2 ]]; then
        time_limit="12:00:00"
        memory="$H2_MEMORY"
        runner_args="--trait $TRAITS --stem $stem h2"
    fi

    sbatch --parsable \
        --job-name="fd_${stage}_${safe_name}" \
        --partition="$PARTITION" \
        --cpus-per-task="$CPUS" \
        --mem="$memory" \
        --time="$time_limit" \
        --output="$LOG_DIR/${stage}.${safe_name}.%j.out" \
        --error="$LOG_DIR/${stage}.${safe_name}.%j.err" \
        "${dependency_args[@]}" \
        --wrap="set -eu; cd '$PIPELINE_ROOT'; export PYTHONNOUSERSITE=1; export PYTHONPATH='$PIPELINE_ROOT:$PIPELINE_ROOT/.deps'; python3 runners/run_gwas_ldsc.py --global-config '$GLOBAL_CONFIG' --threads '$CPUS' $runner_args"
}

h2_jobs=()
: > "$LOG_DIR/submitted_jobs.tsv"
for stem in "${stems[@]}"; do
    annot_job="$(submit_runner_job annot "$stem")"
    h2_job="$(submit_runner_job h2 "$stem" "$annot_job")"
    h2_jobs+=("$h2_job")
    printf '%s\t%s\t%s\n' "$stem" "$annot_job" "$h2_job" \
        | tee -a "$LOG_DIR/submitted_jobs.tsv"
done

dependency="$(IFS=:; echo "${h2_jobs[*]}")"
collect_job="$(
    sbatch --parsable \
        --job-name="fd_collect_${MODE}" \
        --partition="$PARTITION" \
        --cpus-per-task=1 \
        --mem=4G \
        --time=01:00:00 \
        --dependency="afterok:$dependency" \
        --output="$LOG_DIR/collect.%j.out" \
        --error="$LOG_DIR/collect.%j.err" \
        --wrap="set -eu; python3 '$WORKFLOW_ROOT/collect_foodie_ldsc.py' --results-dir '$RESULTS_DIR' --manifest '$MANIFEST' --output '$RUNS_ROOT/collect/${REPLICATE}_${MODE}_enrichment.tsv'"
)"
echo "collect\t$collect_job" | tee -a "$LOG_DIR/submitted_jobs.tsv"
