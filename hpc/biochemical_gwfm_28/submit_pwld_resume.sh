#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
TRAITS_TSV="${TRAITS_TSV:-$SCRIPT_DIR/traits_28.tsv}"
LDM_EIGEN="${LDM_EIGEN:-/__vartfbridge__/work/GCTB/hg38_13M_eigen_coordinate_view_20260902}"
BIO_ROOT="${BIO_ROOT:-/__vartfbridge__/work/biochemical_28_gwfm_hg38_20260902}"
MCH_ROOT="${MCH_ROOT:-/__vartfbridge__/work/gctb_hg38_validation_mch_20260902}"
PARTITION="${SLURM_PARTITION:-cpu2}"
BIO_PARTITION="${BIO_PARTITION:-cpu1,cpu2}"
GWFM_CONCURRENT="${GWFM_CONCURRENT:-8}"
GCTB="${GCTB:-/__vartfbridge__/shared/software/GCTB/2.5.4/gctb}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"

[[ -x "$GCTB" ]] || { echo "Missing GCTB executable: $GCTB" >&2; exit 1; }
[[ -x "$SBATCH" ]] || { echo "Missing sbatch executable: $SBATCH" >&2; exit 1; }
[[ -s "$LDM_EIGEN/snp.info" ]] || { echo "Missing $LDM_EIGEN/snp.info" >&2; exit 1; }
[[ -s "$LDM_EIGEN/ldm.info" ]] || { echo "Missing $LDM_EIGEN/ldm.info" >&2; exit 1; }
[[ -s "$TRAITS_TSV" ]] || { echo "Missing $TRAITS_TSV" >&2; exit 1; }

mkdir -p "$LDM_EIGEN/log" "$BIO_ROOT/log" "$BIO_ROOT/run_metadata" \
    "$MCH_ROOT/log" "$MCH_ROOT/run_metadata"

pwld_file="$LDM_EIGEN/rsq0.5.pwld"
dependency_args=()
pwld_job="existing"
if [[ ! -s "$pwld_file" ]]; then
    pwld_job=$(
        "$SBATCH" --parsable --job-name=gctb_hg38_pwld --partition="$PARTITION" \
            --cpus-per-task=32 --mem=400G --time=3-00:00:00 \
            --output="$LDM_EIGEN/log/pwld.%j.out" \
            --error="$LDM_EIGEN/log/pwld.%j.err" \
            --wrap="'$GCTB' --get-pwld --ldm-eigen '$LDM_EIGEN' --rsq 0.5 --thread 32 --out '$LDM_EIGEN/rsq0.5'"
    )
    dependency_args=(--dependency="afterok:$pwld_job")
fi

mch_job=$(
    "$SBATCH" --parsable --job-name=mch_hg38_gwfm_fix --partition="$PARTITION" \
        --nodes=1 --cpus-per-task=32 --mem=400G --time=3-00:00:00 \
        "${dependency_args[@]}" \
        --output="$MCH_ROOT/log/gwfm_fix.%j.out" \
        --error="$MCH_ROOT/log/gwfm_fix.%j.err" \
        "$SCRIPT_DIR/run_mch_hg38_validation.sh"
)

bio_job=$(
    "$SBATCH" --parsable --job-name=bio28_gwfm_fix --partition="$BIO_PARTITION" \
        --nodes=1 --cpus-per-task=32 --mem=400G --time=3-00:00:00 \
        --array="0-27%${GWFM_CONCURRENT}" "${dependency_args[@]}" \
        --output="$BIO_ROOT/log/gwfm_fix.%A_%a.out" \
        --error="$BIO_ROOT/log/gwfm_fix.%A_%a.err" \
        "$SCRIPT_DIR/run_gwfm_task.sh" "$TRAITS_TSV" "$BIO_ROOT"
)

status_job=$(
    "$SBATCH" --parsable --job-name=bio28_gwfm_fix_status --partition="$BIO_PARTITION" \
        --cpus-per-task=1 --mem=4G --time=01:00:00 \
        --dependency="afterany:$bio_job" \
        --output="$BIO_ROOT/log/status_fix.%j.out" \
        --error="$BIO_ROOT/log/status_fix.%j.err" \
        --wrap="python3 '$SCRIPT_DIR/collect_status.py' --traits '$TRAITS_TSV' --output-root '$BIO_ROOT' --output '$BIO_ROOT/run_metadata/status.tsv'"
)

submission="$BIO_ROOT/run_metadata/pwld_resume_submission.$(date +%Y%m%d_%H%M%S).tsv"
{
    printf 'stage\tjob_id\tdependency\n'
    printf 'generate_pwld\t%s\t\n' "$pwld_job"
    printf 'validate_mch\t%s\t%s\n' "$mch_job" "$pwld_job"
    printf 'resume_biochemical_28\t%s\t%s\n' "$bio_job" "$pwld_job"
    printf 'collect_biochemical_status\t%s\t%s\n' "$status_job" "$bio_job"
} > "$submission"

echo "pwld=$pwld_job mch=$mch_job biochemical=$bio_job status=$status_job"
echo "submission=$submission"
