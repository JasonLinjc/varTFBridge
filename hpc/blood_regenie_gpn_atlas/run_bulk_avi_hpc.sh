#!/usr/bin/env bash
#SBATCH --job-name=ery14_bulk_avi
#SBATCH --partition=cpu2
#SBATCH --array=1-22%8
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=08:00:00

set -euo pipefail

TASK_ROOT="${1:?Pass the staged task root as the first argument}"
PYTHON="${PYTHON:-/__vartfbridge__/shared/software/Miniconda3/bin/python}"
RESOURCE="/__vartfbridge__/references/project/ENCODE_CRE/data/AlphaGenome_mask/alphagenome_variant_impact_score_snvs.tsv.gz"
CHROM="${SLURM_ARRAY_TASK_ID:?Submit this script as a chromosome array}"
export POLARS_MAX_THREADS="${SLURM_CPUS_PER_TASK:-2}"

if [[ ! "$CHROM" =~ ^([1-9]|1[0-9]|2[0-2])$ ]]; then
    exit 2
fi

"$PYTHON" "$TASK_ROOT/scripts/annotate_regenie_gpn_atlas.py" tabix \
    --variants "$TASK_ROOT/inputs/chr${CHROM}.parquet" \
    --resource "$RESOURCE" \
    --kind avi \
    --columns chrom pos ref alt raw_score phred \
    --window-bp 10000 \
    --output "$TASK_ROOT/avi/chr${CHROM}"
