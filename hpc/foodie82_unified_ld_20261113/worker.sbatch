#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
batch=${2:?}
threads=${SLURM_CPUS_PER_TASK:?}
export OPENBLAS_NUM_THREADS="$threads" OMP_NUM_THREADS="$threads" MKL_NUM_THREADS="$threads"
export PYTHONDONTWRITEBYTECODE=1
tools=/__vartfbridge__/work/software
py=/__vartfbridge__/shared/software/Miniconda3/bin/python
indices=$(sed -n "$((SLURM_ARRAY_TASK_ID+2))p" "$root/$batch")
[[ "$indices" =~ ^[0-9]+(,[0-9]+)*$ ]]
IFS=, read -ra loci <<< "$indices"
failed=0
for i in "${loci[@]}"; do
    d="$root/loci/$i"
    if ! mkdir "$d"; then
        echo "Existing result directory: $d"
        failed=1
        continue
    fi
    if ! timeout 2h "$py" -u "$root/workflow/prepare.py" "$root" "$i" "$d" > "$d/prepare.log" 2>&1; then
        touch "$d/preparation.failed"
        failed=1
        continue
    fi
    if timeout 2h "$tools/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64" \
        --sss --in-files "$d/finemap/master" --n-causal-snps 10 --n-threads "$threads" --log \
        > "$d/finemap/runner.log" 2>&1 && [[ -s "$d/finemap/output.snp" && -s "$d/finemap/output.log_sss" ]]; then
        touch "$d/finemap/executed.success"
    else
        touch "$d/finemap/execution.failed"
        failed=1
    fi
    mkdir "$d/susie"
    if LD_REFERENCE_N=24986 MAX_CAUSAL=10 timeout 16h "$tools/susieR_0.14.2/bin/Rscript" \
        "$root/workflow/run_susie.R" "$d/summary.tsv" "$d/ld.ld" "$d/susie" \
        > "$d/susie/runner.log" 2>&1 && [[ -s "$d/susie/pip.tsv" && -s "$d/susie/diagnostics.tsv" ]]; then
        touch "$d/susie/executed.success"
    else
        touch "$d/susie/execution.failed"
        failed=1
    fi
done
exit "$failed"
