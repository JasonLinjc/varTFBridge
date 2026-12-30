#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${1:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/cfoot_prjna1140376}"
ENV_DIR="${WORK_ROOT}/software/foottrack_env"
SOURCE_DIR="${WORK_ROOT}/software/src"
REFERENCE_DIR="${WORK_ROOT}/reference"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

test -f "${WORK_ROOT}/status/setup/CONDA_ENV_READY"
mkdir -p "${SOURCE_DIR}" "${WORK_ROOT}/status/setup"

if [[ ! -d "${SOURCE_DIR}/FootTrack-main" ]]; then
    tar -xzf "${REFERENCE_DIR}/FootTrack-main.tar.gz" -C "${SOURCE_DIR}"
fi
if [[ ! -d "${SOURCE_DIR}/BASAL-main" ]]; then
    tar -xzf "${REFERENCE_DIR}/BASAL-main.tar.gz" -C "${SOURCE_DIR}"
fi

# FootTrack 1.1.0 has one legacy Series integer lookup in BINDetect.  With
# pandas 3 this is treated as a label (and raises KeyError); the adjacent
# branch already uses the intended positional lookup.
BINDETECT_PY="${SOURCE_DIR}/FootTrack-main/foottrack/tools/bindetect.py"
if grep -q 'info_table.at\[names\[i\], base + "_highlighted"\] = True' "${BINDETECT_PY}"; then
    sed -i 's/info_table.at\[names\[i\], base + "_highlighted"\] = True/info_table.at[names.iloc[i], base + "_highlighted"] = True/' \
        "${BINDETECT_PY}"
fi
grep -Fq 'info_table.at[names.iloc[i], base + "_highlighted"] = True' "${BINDETECT_PY}"

export PATH="${ENV_DIR}/bin:${PATH}"
export CPPFLAGS="-I${ENV_DIR}/include ${CPPFLAGS:-}"
export LDFLAGS="-L${ENV_DIR}/lib -Wl,-rpath,${ENV_DIR}/lib ${LDFLAGS:-}"

# BASAL 2024 stores the paired-end @PG command line in a 256-byte stack
# buffer.  Absolute Lustre paths exceed that size and trigger glibc's buffer
# overflow protection before the first read is aligned.  Increase only that
# header-formatting buffer; the generated SAM header content is unchanged.
if grep -q 'char _ch\[256\]; string _str="@HD' "${SOURCE_DIR}/BASAL-main/main.cpp"; then
    sed -i 's/char _ch\[256\]; string _str="@HD/char _ch[8192]; string _str="@HD/' \
        "${SOURCE_DIR}/BASAL-main/main.cpp"
fi
grep -q 'char _ch\[8192\]; string _str="@HD' "${SOURCE_DIR}/BASAL-main/main.cpp"

make -C "${SOURCE_DIR}/BASAL-main" -j "${THREADS}"
# Compute nodes have no outbound network.  Reuse the setuptools, wheel, numpy,
# and Cython already provisioned in the environment instead of asking pip to
# create an isolated build environment and download them again.
"${ENV_DIR}/bin/pip" install --no-build-isolation --no-deps -e "${SOURCE_DIR}/FootTrack-main"

test -x "${SOURCE_DIR}/BASAL-main/basal"
"${ENV_DIR}/bin/FootTrack" --version
# BASAL prints its help successfully but exits nonzero, so executable presence is
# the reliable installation check here.
touch "${WORK_ROOT}/status/setup/SOFTWARE_READY"
