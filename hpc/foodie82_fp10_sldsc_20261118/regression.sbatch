#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
batch=${2:?}
cd "$root"
export PYTHONDONTWRITEBYTECODE=1
line=$(sed -n "$((SLURM_ARRAY_TASK_ID+2))p" "$batch")
IFS=$'\t' read -r id panel cell slug annotation stem trait sumstats expected _ <<< "$line"
echo "task=$id trait=$trait cell=$cell annotation=$annotation"
s=/__vartfbridge__/shared
pipeline="$s/TFBS_calling_benchmarking/pipeline"
workflow="/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow"
export PYTHONNOUSERSITE=1
export PYTHONPATH="$pipeline:$pipeline/.deps"
python3 "$workflow/run_external_h2_task.py" \
    --pipeline-root "$pipeline" --global-config "$pipeline/config.global.toml" \
    --trait "$trait" --sumstats "$sumstats" --stem "$stem" \
    --results-dir "$(dirname "$expected")" --threads "${SLURM_CPUS_PER_TASK:-2}"
python3 - "$root" "$batch" "$SLURM_ARRAY_TASK_ID" <<'PY'
import sys
from pathlib import Path
sys.path.insert(0,sys.argv[1])
from prepare import load,validated_result
r=load(Path(sys.argv[2]))[int(sys.argv[3])]
assert validated_result(Path(r['expected_result']),r), r
PY
