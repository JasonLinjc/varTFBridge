#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${1:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/cfoot_prjna1140376}"
SBATCH="/__vartfbridge__/slurm/sbatch"
STATUS_DIR="${WORK_ROOT}/status/submission"
LOG_DIR="${WORK_ROOT}/logs/slurm"
IDS_FILE="${STATUS_DIR}/job_ids_foottrack_resume.tsv"

test -f "${WORK_ROOT}/status/setup/SOFTWARE_READY"
mkdir -p "${STATUS_DIR}" "${LOG_DIR}"
if [[ -s "${IDS_FILE}" ]]; then
    cat "${IDS_FILE}"
    exit 0
fi

PREPROCESS_JOBS=()
for task in 0 1 2 3; do
    if [[ "${task}" -lt 2 ]]; then partition="cpu1"; else partition="cpu2"; fi
    job="$(${SBATCH} --parsable --partition="${partition}" --job-name="cfoot_ft_${task}" \
        --array="${task}" --cpus-per-task=32 --mem=160G --time=3-00:00:00 \
        --output="${LOG_DIR}/foottrack_resume.%A_%a.out" \
        --error="${LOG_DIR}/foottrack_resume.%A_%a.err" \
        "${WORK_ROOT}/workflow/preprocess_foottrack_task.sh" "${WORK_ROOT}")"
    PREPROCESS_JOBS+=("${job%%;*}")
done

PRE_DEP="afterok:$(IFS=:; echo "${PREPROCESS_JOBS[*]}")"
HEPG2_JOB="$(${SBATCH} --parsable --partition=cpu1 --job-name=cfoot_HepG2_final \
    --dependency="${PRE_DEP}" --cpus-per-task=32 --mem=160G --time=3-00:00:00 \
    --output="${LOG_DIR}/bindetect_final.HepG2.%j.out" \
    --error="${LOG_DIR}/bindetect_final.HepG2.%j.err" \
    "${WORK_ROOT}/workflow/run_bindetect_cell.sh" "${WORK_ROOT}" HepG2)"
HEPG2_JOB="${HEPG2_JOB%%;*}"

K562_JOB="$(${SBATCH} --parsable --partition=cpu2 --job-name=cfoot_K562_final \
    --dependency="${PRE_DEP}" --cpus-per-task=32 --mem=160G --time=3-00:00:00 \
    --output="${LOG_DIR}/bindetect_final.K562.%j.out" \
    --error="${LOG_DIR}/bindetect_final.K562.%j.err" \
    "${WORK_ROOT}/workflow/run_bindetect_cell.sh" "${WORK_ROOT}" K562)"
K562_JOB="${K562_JOB%%;*}"

MERGE_JOB="$(${SBATCH} --parsable --partition=cpu1 --job-name=cfoot_merge_final \
    --dependency="afterok:${HEPG2_JOB}:${K562_JOB}" --cpus-per-task=2 --mem=16G --time=04:00:00 \
    --output="${LOG_DIR}/merge_final.%j.out" --error="${LOG_DIR}/merge_final.%j.err" \
    "${WORK_ROOT}/workflow/merge_footprints_task.sh" "${WORK_ROOT}")"
MERGE_JOB="${MERGE_JOB%%;*}"

{
    for task in 0 1 2 3; do
        printf 'foottrack_%s\t%s\n' "${task}" "${PREPROCESS_JOBS[${task}]}"
    done
    printf 'bindetect_HepG2\t%s\n' "${HEPG2_JOB}"
    printf 'bindetect_K562\t%s\n' "${K562_JOB}"
    printf 'merge\t%s\n' "${MERGE_JOB}"
} > "${IDS_FILE}"

cat "${IDS_FILE}"
