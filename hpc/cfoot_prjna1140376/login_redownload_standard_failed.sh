#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${1:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/cfoot_prjna1140376}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MANIFEST="${SCRIPT_DIR}/fastq_manifest.tsv"
FASTQ_DIR="${WORK_ROOT}/fastq"
STATUS_DIR="${WORK_ROOT}/status/download"
PARALLEL="${CFOOT_DOWNLOAD_PARALLEL:-2}"

mkdir -p "${FASTQ_DIR}" "${STATUS_DIR}" "${WORK_ROOT}/logs"
command -v curl >/dev/null

download_one_clean() {
    local run="$1"
    local mate="$2"
    local url="$3"
    local expected_md5="$4"
    local expected_bytes="$5"
    local output="${FASTQ_DIR}/${run}_${mate}.fastq.gz"
    local marker="${STATUS_DIR}/${run}_${mate}.ok"
    local temporary="${output}.clean.part"
    local legacy_partial actual_md5 actual_bytes

    if [[ -s "${output}" && -f "${marker}" ]]; then
        echo "verified-existing ${run}_${mate}"
        return 0
    fi

    if [[ ! -e "${temporary}" ]]; then
        legacy_partial="$(find "${FASTQ_DIR}" -maxdepth 1 -type f \
            -name "${run}_${mate}.fastq.gz.clean.*.part" \
            -printf '%s\t%p\n' | sort -nr | awk 'NR == 1 {sub(/^[^\t]+\t/, ""); print; exit}')"
        if [[ -n "${legacy_partial}" ]]; then
            mv "${legacy_partial}" "${temporary}"
            echo "adopted-partial ${run}_${mate} $(stat -c %s "${temporary}")"
        fi
    fi

    actual_bytes="$(stat -c %s "${temporary}" 2>/dev/null || printf 0)"
    while [[ "${actual_bytes}" -lt "${expected_bytes}" ]]; do
        echo "resume-download ${run}_${mate} offset=${actual_bytes}"
        if curl --fail --location --http1.1 --continue-at - \
            --connect-timeout 60 --speed-time 300 --speed-limit 1024 \
            --output "${temporary}" "${url}"; then
            :
        else
            curl_status=$?
            actual_bytes="$(stat -c %s "${temporary}" 2>/dev/null || printf 0)"
            echo "reconnect ${run}_${mate} curl_status=${curl_status} offset=${actual_bytes}" >&2
            sleep 15
        fi
        actual_bytes="$(stat -c %s "${temporary}" 2>/dev/null || printf 0)"
    done

    [[ "${actual_bytes}" == "${expected_bytes}" ]] || {
        echo "Size failure for ${run}_${mate}: ${actual_bytes} != ${expected_bytes}" >&2
        return 1
    }
    actual_md5="$(md5sum "${temporary}" | awk '{print $1}')"
    [[ "${actual_md5}" == "${expected_md5}" ]] || {
        echo "MD5 failure for ${run}_${mate}: ${actual_md5} != ${expected_md5}" >&2
        return 1
    }
    gzip -t "${temporary}"
    mv "${temporary}" "${output}"
    touch "${marker}"
    echo "verified-new ${run}_${mate}"
}

export -f download_one_clean
export FASTQ_DIR STATUS_DIR

tail -n +2 "${MANIFEST}" \
    | awk -F '\t' 'BEGIN {OFS="\t"} $3 == "cFOOT" {print $1,$5,$6,$7,$8}' \
    | xargs -P "${PARALLEL}" -n 5 bash -c 'download_one_clean "$@"' _

expected="$(awk -F '\t' 'NR > 1 && $3 == "cFOOT" {n++} END {print n+0}' "${MANIFEST}")"
complete=0
while IFS=$'\t' read -r run cell assay replicate mate url md5 bytes; do
    [[ "${assay}" == "cFOOT" ]] || continue
    [[ -f "${STATUS_DIR}/${run}_${mate}.ok" ]] && complete=$((complete + 1))
done < <(tail -n +2 "${MANIFEST}")
[[ "${complete}" -eq "${expected}" ]]
date -Is > "${STATUS_DIR}/STANDARD_CFOOT_COMPLETE"
echo "All ${complete} standard-cFOOT FASTQs are verified"
