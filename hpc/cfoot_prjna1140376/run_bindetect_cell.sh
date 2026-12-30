#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${1:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/cfoot_prjna1140376}"
CELL_LINE="${2:?Cell line is required}"
ENV_DIR="${WORK_ROOT}/software/foottrack_env"
SAMPLES="${WORK_ROOT}/workflow/samples.tsv"
GENOME="${WORK_ROOT}/reference/hg38.fa"
PEAKS="${WORK_ROOT}/reference/atac/${CELL_LINE}_open_chromatin.hg38.bed"
MOTIFS="${WORK_ROOT}/reference/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt"
OUTDIR="${WORK_ROOT}/results/${CELL_LINE}/bindetect"
THREADS="${SLURM_CPUS_PER_TASK:-16}"

export PATH="${ENV_DIR}/bin:${PATH}"
# Keep Python multiprocessing sockets below the AF_UNIX path-length limit.
export TMPDIR="/tmp/cfoot_bindetect_${SLURM_JOB_ID:-$$}_${CELL_LINE}"
mkdir -p "${OUTDIR}" "${WORK_ROOT}/status/bindetect" "${TMPDIR}"

SIGNALS=()
NAMES=()
while IFS=$'\t' read -r RUN CELL ASSAY REPLICATE; do
    [[ "${CELL}" == "${CELL_LINE}" ]] || continue
    test -f "${WORK_ROOT}/status/preprocess/${RUN}.complete"
    SIGNALS+=("${WORK_ROOT}/runs/${RUN}/foottrack/scores/${RUN}.footprint_score.bw")
    NAMES+=("${RUN}")
done < <(tail -n +2 "${SAMPLES}")

FootTrack BINDetect --motifs "${MOTIFS}" --signals "${SIGNALS[@]}" \
    --cond-names "${NAMES[@]}" --genome "${GENOME}" --peaks "${PEAKS}" \
    --outdir "${OUTDIR}" --prefix "${CELL_LINE}" --cores "${THREADS}" \
    --bound-pvalue 5e-2 --naming name --skip-excel --verbosity 4

touch "${WORK_ROOT}/status/bindetect/${CELL_LINE}.complete"
