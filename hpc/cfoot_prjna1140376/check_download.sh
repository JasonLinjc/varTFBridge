#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${1:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/cfoot_prjna1140376}"
MANIFEST="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/fastq_manifest.tsv"

expected_files="$(awk -F '\t' 'NR>1 && $3 == "cFOOT" {n++} END {print n+0}' "${MANIFEST}")"
complete_files=0
verified_bytes=0
while IFS=$'\t' read -r run cell assay replicate mate url md5 bytes; do
    [[ "${assay}" == "cFOOT" ]] || continue
    if [[ -f "${WORK_ROOT}/status/download/${run}_${mate}.ok" ]]; then
        complete_files=$((complete_files + 1))
        verified_bytes=$((verified_bytes + bytes))
    fi
done < <(tail -n +2 "${MANIFEST}")
expected_bytes="$(awk -F '\t' 'NR>1 && $3 == "cFOOT" {s+=$8} END {printf "%.0f", s}' "${MANIFEST}")"

printf 'verified_files\t%s/%s\n' "${complete_files}" "${expected_files}"
printf 'verified_GB\t%.2f\n' "$(awk -v n="${verified_bytes}" 'BEGIN {print n/1000000000}')"
printf 'expected_GB\t%.2f\n' "$(awk -v n="${expected_bytes}" 'BEGIN {print n/1000000000}')"
if [[ -f "${WORK_ROOT}/status/download/STANDARD_CFOOT_COMPLETE" ]]; then
    printf 'state\tCOMPLETE\n'
else
    printf 'state\tRUNNING_OR_PENDING\n'
fi
