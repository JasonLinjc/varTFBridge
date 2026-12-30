#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${1:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/cfoot_prjna1140376}"
ENV_DIR="${WORK_ROOT}/software/foottrack_env"

test -f "${WORK_ROOT}/status/bindetect/HepG2.complete"
test -f "${WORK_ROOT}/status/bindetect/K562.complete"

"${ENV_DIR}/bin/python" "${WORK_ROOT}/workflow/merge_bound_footprints.py" \
    --work-root "${WORK_ROOT}"

touch "${WORK_ROOT}/status/MERGE_COMPLETE"
