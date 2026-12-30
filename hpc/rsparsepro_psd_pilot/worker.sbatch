#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
stage=${2:?}
task=${SLURM_ARRAY_TASK_ID:?}
threads=${SLURM_CPUS_PER_TASK:?}
export OPENBLAS_NUM_THREADS="$threads" OMP_NUM_THREADS="$threads" MKL_NUM_THREADS="$threads"
export PYTHONDONTWRITEBYTECODE=1
py=/__vartfbridge__/shared/software/Miniconda3/bin/python
code="$root/workflow"
if [[ "$stage" == prepare ]]; then
    "$py" "$code/prepare.py" "$root" "$task"
    row=$(sed -n "$((task+2))p" "$root/branches.tsv")
    IFS=$'\t' read -r index branch source exclude <<< "$row"
    d="$root/branches/$branch"
    "$py" "$code/order_locus_inputs.py" --raw-summary "$source/summary.tsv" \
        --snplist "$d/ld.snplist" --ld "$d/ld.ld" --output-dir "$d"
    touch "$d/prepared.success"
    exit
fi
row=$(sed -n "$((task+2))p" "$root/branches.tsv")
IFS=$'\t' read -r index branch source exclude <<< "$row"
d="$root/branches/$branch"
[[ -f "$d/prepared.success" ]]
case "$stage" in
    rsparsepro)
        mkdir "$d/rsparsepro"
        "$py" "$root/software/RSparsePro_LD/src/rsparsepro_ld.py" \
            --z "$d/rsparsepro_input.tsv" --ld "$d/ld.ld" --save "$d/rsparsepro/fit" \
            --K 10 --cthres 0.95
        [[ -s "$d/rsparsepro/fit.rsparsepro.txt" && -s "$d/rsparsepro/fit.rsparsepro.log" ]]
        ;;
    susie)
        mkdir "$d/susie"
        SUSIE_MAX_ITER=1000 LD_REFERENCE_N=24986 MAX_CAUSAL=10 \
            /__vartfbridge__/work/software/susieR_0.14.2/bin/Rscript \
            "$code/run_susie.R" "$d/summary.tsv" "$d/ld.ld" "$d/susie"
        [[ -s "$d/susie/pip.tsv" && -s "$d/susie/diagnostics.tsv" && -s "$d/susie/credible_sets.tsv" ]]
        ;;
    finemap)
        /__vartfbridge__/work/software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64 \
            --sss --in-files "$d/finemap/master" --n-causal-snps 10 \
            --prob-cred-set 0.95 --n-threads "$threads" --log
        [[ -s "$d/finemap/output.snp" && -s "$d/finemap/output.log_sss" ]]
        ;;
    *) exit 2 ;;
esac
touch "$d/$stage/executed.success"
