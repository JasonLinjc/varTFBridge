#!/usr/bin/env bash
set -euo pipefail

if [[ "$#" -ne 2 ]]; then
    echo "usage: $0 RUN MATE" >&2
    exit 2
fi

RUN="$1"
MATE="$2"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MANIFEST="${SCRIPT_DIR}/fastq_manifest.tsv"
LOCAL_STAGE="${CFOOT_LOCAL_STAGE:-/tmp/cfoot_prjna1140376_stage}"
PARALLEL="${CFOOT_RANGE_PARALLEL:-16}"
CHUNK_BYTES="${CFOOT_CHUNK_BYTES:-67108864}"

row="$(awk -F '\t' -v run="${RUN}" -v mate="${MATE}" '$1 == run && $3 == "cFOOT" && $5 == mate { print; exit }' "${MANIFEST}")"
[[ -n "${row}" ]] || { echo "No cFOOT manifest row for ${RUN} mate ${MATE}" >&2; exit 1; }
IFS=$'\t' read -r run cell assay replicate mate url expected_md5 expected_bytes <<< "${row}"

label="${run}_${mate}.fastq.gz"
segment_dir="${LOCAL_STAGE}/${label}.segments"
total_chunks=$(((expected_bytes + CHUNK_BYTES - 1) / CHUNK_BYTES))
mkdir -p "${segment_dir}"

file_size() {
    stat -f %z "$1" 2>/dev/null || stat -c %s "$1"
}

download_chunk() {
    local start="$1"
    local end="$2"
    local destination="$3"
    local expected_size=$((end - start + 1))
    local temporary="${destination}.prefetch.$$.tmp"
    local observed_size

    if [[ -s "${destination}" ]]; then
        observed_size="$(file_size "${destination}")"
        [[ "${observed_size}" -eq "${expected_size}" ]] && return 0
    fi

    while true; do
        rm -f "${temporary}"
        if curl --fail --silent --show-error --location --http1.1 \
            --connect-timeout 60 --speed-time 300 --speed-limit 1024 \
            --range "${start}-${end}" --output "${temporary}" "${url}"; then
            observed_size="$(file_size "${temporary}")"
            if [[ "${observed_size}" -eq "${expected_size}" ]]; then
                mv "${temporary}" "${destination}"
                return 0
            fi
            echo "prefetch-range-size-mismatch start=${start} end=${end} observed=${observed_size}" >&2
        else
            echo "prefetch-range-reconnect start=${start} end=${end}" >&2
        fi
        sleep 15
    done
}

echo "local-prefetch ${label} bytes=${expected_bytes} chunks=${total_chunks} parallel=${PARALLEL}"
batch_start=0
while [[ "${batch_start}" -lt "${total_chunks}" ]]; do
    pids=()
    batch_end=$((batch_start + PARALLEL))
    [[ "${batch_end}" -gt "${total_chunks}" ]] && batch_end="${total_chunks}"
    for ((chunk = batch_start; chunk < batch_end; chunk++)); do
        start=$((chunk * CHUNK_BYTES))
        end=$((start + CHUNK_BYTES - 1))
        [[ "${end}" -ge "${expected_bytes}" ]] && end=$((expected_bytes - 1))
        destination="${segment_dir}/segment.$(printf '%06d' "${chunk}")"
        download_chunk "${start}" "${end}" "${destination}" &
        pids+=("$!")
    done
    for pid in "${pids[@]}"; do
        wait "${pid}"
    done
    batch_start="${batch_end}"
    completed_bytes="$(du -sk "${segment_dir}" | awk '{print $1*1024}')"
    echo "local-prefetch-progress ${label} chunks=${batch_end}/${total_chunks} completed_bytes=${completed_bytes}"
done

date '+%Y-%m-%dT%H:%M:%S%z' > "${segment_dir}/PREFETCH_SEGMENTS_COMPLETE"
echo "local-prefetch-complete ${label} expected_md5=${expected_md5}"
