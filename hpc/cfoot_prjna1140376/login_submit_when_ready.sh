#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${1:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/cfoot_prjna1140376}"
SBATCH="/__vartfbridge__/slurm/sbatch"
STATUS_DIR="${WORK_ROOT}/status/submission"
LOG_DIR="${WORK_ROOT}/logs/slurm"
mkdir -p "${STATUS_DIR}" "${LOG_DIR}"

if [[ -f "${STATUS_DIR}/SUBMITTED" ]]; then
    echo "Pipeline was already submitted"
    exit 0
fi

until [[ -f "${WORK_ROOT}/status/download/STANDARD_CFOOT_COMPLETE" && -f "${WORK_ROOT}/status/setup/CONDA_ENV_READY" ]]; do
    sleep 300
done

BUILD_JOB="$(${SBATCH} --parsable --partition=cpu1 --job-name=cfoot_build \
    --cpus-per-task=16 --mem=32G --time=06:00:00 \
    --output="${LOG_DIR}/build.%j.out" --error="${LOG_DIR}/build.%j.err" \
    "${WORK_ROOT}/workflow/build_software_task.sh" "${WORK_ROOT}")"
BUILD_JOB="${BUILD_JOB%%;*}"

CPU1_JOB="$(${SBATCH} --parsable --partition=cpu1 --job-name=cfoot_pre_c1 \
    --dependency="afterok:${BUILD_JOB}" --array=0-1%2 \
    --cpus-per-task=24 --mem=120G --time=7-00:00:00 \
    --output="${LOG_DIR}/preprocess.%A_%a.out" --error="${LOG_DIR}/preprocess.%A_%a.err" \
    "${WORK_ROOT}/workflow/preprocess_foottrack_task.sh" "${WORK_ROOT}")"
CPU1_JOB="${CPU1_JOB%%;*}"

CPU2_JOB="$(${SBATCH} --parsable --partition=cpu2 --job-name=cfoot_pre_c2 \
    --dependency="afterok:${BUILD_JOB}" --array=2-3%2 \
    --cpus-per-task=24 --mem=120G --time=7-00:00:00 \
    --output="${LOG_DIR}/preprocess.%A_%a.out" --error="${LOG_DIR}/preprocess.%A_%a.err" \
    "${WORK_ROOT}/workflow/preprocess_foottrack_task.sh" "${WORK_ROOT}")"
CPU2_JOB="${CPU2_JOB%%;*}"

PRE_DEP="afterok:${CPU1_JOB}:${CPU2_JOB}"
HEPG2_JOB="$(${SBATCH} --parsable --partition=cpu1 --job-name=cfoot_HepG2 \
    --dependency="${PRE_DEP}" --cpus-per-task=24 --mem=120G --time=3-00:00:00 \
    --output="${LOG_DIR}/bindetect.HepG2.%j.out" --error="${LOG_DIR}/bindetect.HepG2.%j.err" \
    "${WORK_ROOT}/workflow/run_bindetect_cell.sh" "${WORK_ROOT}" HepG2)"
HEPG2_JOB="${HEPG2_JOB%%;*}"

K562_JOB="$(${SBATCH} --parsable --partition=cpu2 --job-name=cfoot_K562 \
    --dependency="${PRE_DEP}" --cpus-per-task=24 --mem=120G --time=3-00:00:00 \
    --output="${LOG_DIR}/bindetect.K562.%j.out" --error="${LOG_DIR}/bindetect.K562.%j.err" \
    "${WORK_ROOT}/workflow/run_bindetect_cell.sh" "${WORK_ROOT}" K562)"
K562_JOB="${K562_JOB%%;*}"

MERGE_JOB="$(${SBATCH} --parsable --partition=cpu1 --job-name=cfoot_merge \
    --dependency="afterok:${HEPG2_JOB}:${K562_JOB}" --cpus-per-task=2 --mem=16G --time=04:00:00 \
    --output="${LOG_DIR}/merge.%j.out" --error="${LOG_DIR}/merge.%j.err" \
    "${WORK_ROOT}/workflow/merge_footprints_task.sh" "${WORK_ROOT}")"
MERGE_JOB="${MERGE_JOB%%;*}"

{
    printf 'build\t%s\n' "${BUILD_JOB}"
    printf 'preprocess_cpu1\t%s\n' "${CPU1_JOB}"
    printf 'preprocess_cpu2\t%s\n' "${CPU2_JOB}"
    printf 'bindetect_HepG2\t%s\n' "${HEPG2_JOB}"
    printf 'bindetect_K562\t%s\n' "${K562_JOB}"
    printf 'merge\t%s\n' "${MERGE_JOB}"
} > "${STATUS_DIR}/job_ids.tsv"
touch "${STATUS_DIR}/SUBMITTED"
