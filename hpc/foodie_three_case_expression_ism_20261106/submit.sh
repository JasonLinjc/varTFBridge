#!/usr/bin/env bash
set -euo pipefail
ROOT=/__vartfbridge__/work/varTFBridge/foodie_three_case_expression_ism_20261106
PY=/__vartfbridge__/conda/envs/alphagenome_env/bin/python
test ! -e "$ROOT/submission.json"
test ! -e "$ROOT/production_job_id.txt"
"$PY" -c 'import json,sys; assert json.load(open(sys.argv[1]))["status"]=="passed"' "$ROOT/gate/receipt.json"
JOB=$(sbatch --parsable -p gpu31,gpu33,gpu37 --gres=gpu:1 -c 4 --mem=48G -t 02:00:00 \
    --array=0-17%4 -J exprISM -o "$ROOT/logs/predict.%A_%a.log" \
    --wrap="export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4; $PY $ROOT/code/predict.py --root $ROOT --mode production --task \$SLURM_ARRAY_TASK_ID")
printf '%s\n' "$JOB" > "$ROOT/production_job_id.txt"
COLLECT=$(sbatch --parsable -p cpu_short -c 2 --mem=8G -t 00:30:00 --dependency="afterok:$JOB" \
    -J exprISMcollect -o "$ROOT/logs/collect.%j.log" \
    --wrap="export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2; $PY $ROOT/code/collect.py --root $ROOT")
"$PY" - "$ROOT/submission.json" "$JOB" "$COLLECT" <<'PY'
import json,sys,time
from pathlib import Path
d=dict(submitted_unix=time.time(),prediction_array=sys.argv[2],collector=sys.argv[3],tasks=18,max_simultaneous_gpus=4)
Path(sys.argv[1]).write_text(json.dumps(d,indent=2)+'\n');print(json.dumps(d))
PY
