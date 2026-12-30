#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${1:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/cfoot_prjna1140376}"
CONDA="/__vartfbridge__/shared/software/Miniconda3/bin/conda"
ENV_DIR="${WORK_ROOT}/software/foottrack_env"

mkdir -p "${WORK_ROOT}/software" "${WORK_ROOT}/logs" "${WORK_ROOT}/status/setup"

if [[ ! -x "${ENV_DIR}/bin/python" ]]; then
    "${CONDA}" create -y -p "${ENV_DIR}" -c conda-forge -c bioconda \
        python=3.11 numpy=1.26 pandas scipy statsmodels scikit-learn \
        matplotlib seaborn cython pysam pybedtools pybigwig moods \
        pypdf2 xlsxwriter adjusttext logomaker boto3 pyyaml kneed \
        fastqc trim-galore samtools bedtools picard ucsc-bedgraphtobigwig \
        datamash pip
fi

for executable in python fastqc trim_galore samtools bedtools picard bedGraphToBigWig datamash; do
    test -x "${ENV_DIR}/bin/${executable}"
done

touch "${WORK_ROOT}/status/setup/CONDA_ENV_READY"
