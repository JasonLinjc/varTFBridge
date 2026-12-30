#!/usr/bin/env bash
set -euo pipefail
cd "$1"
batch="$2"
line="$(sed -n "$((SLURM_ARRAY_TASK_ID+2))p" "$batch")"
[[ -n "$line" ]]
IFS=$'\t' read -r id panel cell slug annotation stem trait sumstats expected _ <<< "$line"
echo "task=$id panel=$panel cell=$cell annotation=$annotation trait=$trait"
s=/__vartfbridge__/shared
pipeline="$s/TFBS_calling_benchmarking/pipeline"
workflow="/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow"
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$pipeline:$pipeline/.deps"
python3 "$workflow/run_external_h2_task.py" \
    --pipeline-root "$pipeline" --global-config "$pipeline/config.global.toml" \
    --trait "$trait" --sumstats "$sumstats" --stem "$stem" \
    --results-dir "$(dirname "$expected")" --threads "${SLURM_CPUS_PER_TASK:-2}"
test -s "$expected"
test -s "${expected%.results}.log"
python3 - "$batch" "$SLURM_ARRAY_TASK_ID" <<'PY'
import sys
from pathlib import Path
from prepare import load, validated_result

task = load(Path(sys.argv[1]))[int(sys.argv[2])]
if not validated_result(Path(task["expected_result"]), task):
    raise SystemExit("Result failed manifest and LDSC log validation")
PY
