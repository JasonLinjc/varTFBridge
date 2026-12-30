#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:-/__vartfbridge__/ldsc/FANTOM5_CAGE_FOODIE_FP10_29_260902}"
RUNS_ROOT="${RUNS_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc}"
STATUS_DIR="$WORK_ROOT/status"

printf 'downloaded_sources\t%s/10\n' "$(find "$WORK_ROOT/source" -maxdepth 1 -name '*.gz' -type f 2>/dev/null | wc -l)"
for marker in download.complete prepare.complete; do
    if [[ -s "$STATUS_DIR/$marker" ]]; then
        printf '%s\t%s\n' "$marker" "$(cat "$STATUS_DIR/$marker")"
    fi
done

if [[ -s "$STATUS_DIR/submission.tsv" ]]; then
    cat "$STATUS_DIR/submission.tsv"
    job_ids="$(awk -F '\t' 'NR > 1 {print $3}' "$STATUS_DIR/submission.tsv" | paste -sd, -)"
    if [[ -n "$job_ids" ]]; then
        if ! command -v squeue >/dev/null 2>&1 && [[ -x /__vartfbridge__/slurm/squeue ]]; then
            export PATH="/__vartfbridge__/slurm:$PATH"
        fi
        squeue -j "$job_ids" -o '%.18i %.9P %.10T %.10M %.30j %.20R' || true
    fi
fi

for cell in K562 GM12878 HepG2; do
    result_dir="$RUNS_ROOT/results/CAGEFP10BLOOD29_${cell}_29traits_N408112"
    result_count="$(find "$result_dir" -maxdepth 1 -name '*_ldsc.results' -type f 2>/dev/null | wc -l)"
    printf 'results\t%s\t%s/145\n' "$cell" "$result_count"
done
