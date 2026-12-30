#!/usr/bin/env bash
set -euo pipefail
root=${1:?run root}
base=/__vartfbridge__/shared
row=$(awk -F '\t' -v i="${SLURM_ARRAY_TASK_ID:?}" 'NR>1 && $1==i {print; found=1; exit} END {if(!found) exit 1}' "$root/loci.tsv")
IFS=$'\t' read -r index task trait chrom original <<< "$row"
ref="$base/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr${chrom}_GEL"
out="$root/loci/${original##*/}"
mkdir "$out"
ln -s "$original/summary.tsv" "$out/summary.tsv"
mkdir "$out/finemap"
cp -p "$original/finemap/output.log_sss" "$out/finemap/output.log_sss"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:?}" OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export PYTHONDONTWRITEBYTECODE=1
python="$base/software/Miniconda3/bin/python"
PYTHONPATH="$root/workflow" "$python" -u - "$ref" "$original" "$out" <<'PY'
from pathlib import Path
import sys
from make_ld import make_ld
reference, old, new = map(Path, sys.argv[1:])
# The original LD SNP list is frozen. Do not reapply MAF or missingness gates.
make_ld(reference, old / "ld.snplist", new / "ld", maf=0, geno=1)
PY
cmp "$original/ld.snplist" "$out/ld.snplist"
"$python" -u "$root/workflow/audit.py" --locus "$out" --bim "$ref.bim" \
    --freq "/__vartfbridge__/work/blood29_susie_finemap_full_hg38_20260907/frequencies/chr$chrom.frq" \
    --output "$root/qc/$index"
