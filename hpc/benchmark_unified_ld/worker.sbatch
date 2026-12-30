#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
stage=${2:?}
id=${SLURM_ARRAY_TASK_ID:?}
threads=${SLURM_CPUS_PER_TASK:?}
export OPENBLAS_NUM_THREADS="$threads" OMP_NUM_THREADS="$threads" MKL_NUM_THREADS="$threads"
export PYTHONDONTWRITEBYTECODE=1
py=/__vartfbridge__/shared/software/Miniconda3/bin/python
tools=/__vartfbridge__/work/software
if [[ "$stage" == ld ]]; then
    exec "$py" -u "$root/workflow/prepare.py" "$root" "$id"
fi
line=$(sed -n "$((id+2))p" "$root/loci.tsv")
IFS=$'\t' read -r index panel trait locus rest <<< "$line"
d="$root/loci/$panel/$locus"
[[ "$id" == "$index" && -f "$d/prepared.success" ]]
case "$stage" in
    susie)
        mkdir "$d/susie"
        LD_REFERENCE_N=24986 MAX_CAUSAL=10 "$tools/susieR_0.14.2/bin/Rscript" \
            "$root/workflow/run_susie.R" "$d/summary.tsv" "$d/ld.ld" "$d/susie"
        [[ -s "$d/susie/pip.tsv" && -s "$d/susie/diagnostics.tsv" ]]
        ;;
    finemap)
        [[ ! -L "$d/finemap" && ! -e "$d/finemap/output.snp" ]]
        "$tools/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64" \
            --sss --in-files "$d/finemap/master" --n-causal-snps 10 --n-threads "$threads" --log
        [[ -s "$d/finemap/output.snp" && -s "$d/finemap/output.log_sss" ]]
        ;;
    *) exit 2 ;;
esac
touch "$d/$stage/executed.success"
