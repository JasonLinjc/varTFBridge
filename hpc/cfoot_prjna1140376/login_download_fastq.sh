#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${1:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/cfoot_prjna1140376}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MANIFEST="${SCRIPT_DIR}/fastq_manifest.tsv"
FASTQ_DIR="${WORK_ROOT}/fastq"
STATUS_DIR="${WORK_ROOT}/status/download"
ARIA2="${WORK_ROOT}/software/foottrack_env/bin/aria2c"

mkdir -p "${FASTQ_DIR}" "${STATUS_DIR}" "${WORK_ROOT}/logs"

download_one() {
    local run="$1"
    local mate="$2"
    local url="$3"
    local expected_md5="$4"
    local expected_bytes="$5"
    local output="${FASTQ_DIR}/${run}_${mate}.fastq.gz"
    local partial="${output}.part"
    local actual_md5 actual_bytes

    if [[ -s "${output}" ]]; then
        actual_md5="$(md5sum "${output}" | awk '{print $1}')"
        actual_bytes="$(stat -c %s "${output}")"
        if [[ "${actual_md5}" == "${expected_md5}" && "${actual_bytes}" == "${expected_bytes}" ]]; then
            touch "${STATUS_DIR}/${run}_${mate}.ok"
            return 0
        fi
        mv "${output}" "${output}.bad.$(date +%Y%m%d%H%M%S)"
    fi

    if [[ -x "${ARIA2}" ]]; then
        "${ARIA2}" --continue=true --allow-overwrite=true \
            --auto-file-renaming=false --file-allocation=none \
            --max-connection-per-server=8 --split=8 --min-split-size=4M \
            --connect-timeout=60 --timeout=60 --retry-wait=15 \
            --max-tries=0 --console-log-level=warn --summary-interval=0 \
            --dir="$(dirname "${partial}")" --out="$(basename "${partial}")" \
            "${url}"
    else
        wget --continue --tries=0 --timeout=60 --waitretry=15 \
            --progress=dot:giga --output-document="${partial}" "${url}"
    fi

    actual_md5="$(md5sum "${partial}" | awk '{print $1}')"
    actual_bytes="$(stat -c %s "${partial}")"
    if [[ "${actual_md5}" != "${expected_md5}" || "${actual_bytes}" != "${expected_bytes}" ]]; then
        mv "${partial}" "${partial}.bad.$(date +%Y%m%d%H%M%S)"
        echo "Checksum/size failure for ${run} mate ${mate}" >&2
        return 1
    fi
    mv "${partial}" "${output}"
    touch "${STATUS_DIR}/${run}_${mate}.ok"
}

export -f download_one
export FASTQ_DIR STATUS_DIR ARIA2

tail -n +2 "${MANIFEST}" |
    awk -F '\t' 'BEGIN {OFS="\t"} {print $1,$5,$6,$7,$8}' |
    xargs -P 3 -n 5 bash -c 'download_one "$@"' _

touch "${STATUS_DIR}/ALL_COMPLETE"
