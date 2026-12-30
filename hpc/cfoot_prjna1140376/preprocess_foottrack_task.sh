#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${1:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/cfoot_prjna1140376}"
TASK_ID="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"
SCRIPT_DIR="${WORK_ROOT}/workflow"
SAMPLE_LINE="$(sed -n "$((TASK_ID + 2))p" "${SCRIPT_DIR}/samples.tsv")"
IFS=$'\t' read -r RUN CELL_LINE ASSAY REPLICATE <<< "${SAMPLE_LINE}"

ENV_DIR="${WORK_ROOT}/software/foottrack_env"
SOURCE_DIR="${WORK_ROOT}/software/src"
FASTQ_DIR="${WORK_ROOT}/fastq"
SAMPLE_DIR="${WORK_ROOT}/runs/${RUN}"
PEAKS="${WORK_ROOT}/reference/atac/${CELL_LINE}_open_chromatin.hg38.bed"
GENOME="${WORK_ROOT}/reference/hg38.fa"
CHROM_SIZES="${WORK_ROOT}/reference/hg38.primary.chrom.sizes"
BIAS="${SOURCE_DIR}/FootTrack-main/bias/human/nakedDNA.pickle"
THREADS="${SLURM_CPUS_PER_TASK:-16}"

export PATH="${ENV_DIR}/bin:${PATH}"
# Python multiprocessing uses an AF_UNIX socket below TMPDIR.  The full Lustre
# sample path exceeds Linux's socket-path limit, so use a short node-local path.
export TMPDIR="/tmp/cfoot_${SLURM_JOB_ID:-$$}_${RUN}"
mkdir -p "${SAMPLE_DIR}/qc" "${SAMPLE_DIR}/trimmed" "${SAMPLE_DIR}/alignment" \
    "${SAMPLE_DIR}/conversion" "${SAMPLE_DIR}/foottrack/biascorrect" \
    "${SAMPLE_DIR}/foottrack/scores" "${SAMPLE_DIR}/tmp" \
    "${WORK_ROOT}/status/preprocess" "${TMPDIR}"

test -f "${WORK_ROOT}/status/setup/SOFTWARE_READY"
test -f "${WORK_ROOT}/status/download/${RUN}_1.ok"
test -f "${WORK_ROOT}/status/download/${RUN}_2.ok"
test -s "${PEAKS}"

R1="${FASTQ_DIR}/${RUN}_1.fastq.gz"
R2="${FASTQ_DIR}/${RUN}_2.fastq.gz"

if [[ ! -f "${SAMPLE_DIR}/trimmed/.complete" ]]; then
    fastqc --threads 4 --outdir "${SAMPLE_DIR}/qc" "${R1}" "${R2}"
    trim_galore --paired --trim-n --clip_R1 3 --clip_R2 10 \
        --three_prime_clip_R1 3 --three_prime_clip_R2 3 --length 35 \
        --quality 20 --cores 8 --basename "${RUN}" \
        --output_dir "${SAMPLE_DIR}/trimmed" "${R1}" "${R2}"
    touch "${SAMPLE_DIR}/trimmed/.complete"
fi

TRIM_R1="${SAMPLE_DIR}/trimmed/${RUN}_val_1.fq.gz"
TRIM_R2="${SAMPLE_DIR}/trimmed/${RUN}_val_2.fq.gz"
SORTED_BAM="${SAMPLE_DIR}/alignment/${RUN}.sorted.bam"

if [[ ! -f "${SAMPLE_DIR}/alignment/.complete" ]]; then
    "${SOURCE_DIR}/BASAL-main/basal" \
        -a "${TRIM_R1}" -b "${TRIM_R2}" -d "${GENOME}" \
        -m 1 -x 1000 -p "${THREADS}" -r 1 -v 0.06 -s 16 -S 1 \
        -n 0 -g 1 -M C:T -o "${SAMPLE_DIR}/alignment/${RUN}.unsorted.bam" \
        2> "${SAMPLE_DIR}/alignment/${RUN}.basal.log"
    samtools sort -@ "${THREADS}" -T "${TMPDIR}/${RUN}.sort" \
        -o "${SORTED_BAM}" "${SAMPLE_DIR}/alignment/${RUN}.unsorted.bam"
    rm -f "${SAMPLE_DIR}/alignment/${RUN}.unsorted.bam"
    samtools index -@ "${THREADS}" "${SORTED_BAM}"
    samtools flagstat -@ "${THREADS}" "${SORTED_BAM}" \
        > "${SAMPLE_DIR}/qc/${RUN}.flagstat.txt"
    touch "${SAMPLE_DIR}/alignment/.complete"
fi

AVG_PREFIX="${SAMPLE_DIR}/conversion/${RUN}.basal"
AVG_TSV="${AVG_PREFIX}_AvgMod.tsv"
CONVERSION_BG="${SAMPLE_DIR}/conversion/${RUN}.conversion.bedGraph"
CONVERSION_BW="${SAMPLE_DIR}/conversion/${RUN}.conversion.bw"

if [[ ! -f "${SAMPLE_DIR}/conversion/.complete" ]]; then
    "${ENV_DIR}/bin/python" "${SOURCE_DIR}/BASAL-main/basalkit.py" avgmod \
        "${SORTED_BAM}" "${GENOME}" -r -m 1 -i correct -o "${AVG_PREFIX}"
    awk 'BEGIN{OFS="\t"} NR>1 && $1 ~ /^chr([0-9]+|X|Y)$/ && $5 != "NA" {print $1,$2-1,$2,1-$5}' \
        "${AVG_TSV}" | sort -k1,1 -k2,2n > "${CONVERSION_BG}"
    bedGraphToBigWig "${CONVERSION_BG}" "${CHROM_SIZES}" "${CONVERSION_BW}"
    gzip -f "${CONVERSION_BG}"
    gzip -f "${AVG_TSV}"
    touch "${SAMPLE_DIR}/conversion/.complete"
fi

CORRECTED_BW="${SAMPLE_DIR}/foottrack/biascorrect/${RUN}_corrected.bw"
SCORE_BW="${SAMPLE_DIR}/foottrack/scores/${RUN}.footprint_score.bw"

if [[ ! -f "${SAMPLE_DIR}/foottrack/biascorrect/.complete" ]]; then
    FootTrack BiasCorrect --bw "${CONVERSION_BW}" --genome "${GENOME}" \
        --peaks "${PEAKS}" --cores "${THREADS}" --k_flank 10 \
        --score_mat PWM --mode global --window 100 --extend 0 \
        --bias-pkl "${BIAS}" --track-off bias expected uncorrected \
        --prefix "${RUN}" --outdir "${SAMPLE_DIR}/foottrack/biascorrect" \
        --verbosity 4
    touch "${SAMPLE_DIR}/foottrack/biascorrect/.complete"
fi

if [[ ! -f "${SAMPLE_DIR}/foottrack/scores/.complete" ]]; then
    FootTrack ScoreBigwig --signal "${CORRECTED_BW}" --regions "${PEAKS}" \
        --output "${SCORE_BW}" --fp-min 10 --fp-max 10 \
        --flank-min 20 --flank-max 20 --extend 0 --cores "${THREADS}" \
        --verbosity 4
    touch "${SAMPLE_DIR}/foottrack/scores/.complete"
fi

touch "${WORK_ROOT}/status/preprocess/${RUN}.complete"
