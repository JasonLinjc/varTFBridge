#!/usr/bin/env bash
set -euo pipefail
OUTPUT_ROOT=$1
CHROM=${SLURM_ARRAY_TASK_ID:?}
PLINK=/__vartfbridge__/shared/software/Miniconda3/envs/GWAS/bin/plink
LD_PREFIX=/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr${CHROM}_GEL
mkdir -p "$OUTPUT_ROOT/frequencies"
"$PLINK" --bfile "$LD_PREFIX" --freq --keep-allele-order \
    --threads "${SLURM_CPUS_PER_TASK:-4}" --out "$OUTPUT_ROOT/frequencies/chr${CHROM}"
