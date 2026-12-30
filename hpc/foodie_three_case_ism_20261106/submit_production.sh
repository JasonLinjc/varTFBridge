#!/usr/bin/env bash
set -euo pipefail
ROOT=/__vartfbridge__/work/varTFBridge/foodie_three_case_ism_20261106
PY=/__vartfbridge__/conda/envs/alphagenome_env/bin/python
test ! -e "$ROOT/submission.json"
"$PY" -c 'import json,sys; assert json.load(open(sys.argv[1]))["status"]=="passed"' "$ROOT/smoke/0/receipt.json"
ISM_JOB=$(sbatch --parsable -p gpu31,gpu33,gpu37 --gres=gpu:1 -c 4 --mem=48G -t 02:00:00 \
    --array=0-5%3 -J threeISM -o "$ROOT/logs/ism.%A_%a.log" \
    --wrap="export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4; $PY $ROOT/code/run.py --root $ROOT --mode ism --task \$SLURM_ARRAY_TASK_ID")
printf '%s\n' "$ISM_JOB" > "$ROOT/ism_job_id.txt"
EXPR_JOB=$(sbatch --parsable -p gpu31,gpu33,gpu37 --gres=gpu:1 -c 4 --mem=48G -t 01:00:00 \
    --array=0-2%1 -J threeExpr -o "$ROOT/logs/expression.%A_%a.log" \
    --wrap="export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4; $PY $ROOT/code/run.py --root $ROOT --mode expression --task \$SLURM_ARRAY_TASK_ID")
printf '%s\n' "$EXPR_JOB" > "$ROOT/expression_job_id.txt"
COLLECT_JOB=$(sbatch --parsable -p cpu_short -c 2 --mem=8G -t 00:20:00 \
    --dependency="afterok:$ISM_JOB:$EXPR_JOB" -J threeISMcollect -o "$ROOT/logs/collect.%j.log" \
    --wrap="export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2; $PY $ROOT/code/collect.py --root $ROOT")
"$PY" - "$ROOT/submission.json" "$ISM_JOB" "$EXPR_JOB" "$COLLECT_JOB" <<'PY'
import json,sys,time
from pathlib import Path
data=dict(submitted_unix=time.time(),ism_array=sys.argv[2],expression_array=sys.argv[3],
          collector=sys.argv[4],max_simultaneous_gpus=4)
Path(sys.argv[1]).write_text(json.dumps(data,indent=2)+'\n')
print(json.dumps(data))
PY
