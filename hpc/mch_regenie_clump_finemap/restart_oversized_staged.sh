#!/usr/bin/env bash
set -euo pipefail
CODE=${1:?}
ROOT=/__vartfbridge__/work/erythroid15_oversized_joint_hg38_20260921/traits/MCH
LOC="$ROOT/loci/MCHclump_chr6_23495329_38346725"
OUT="$CODE/susie_${SLURM_JOB_ID:?}"
sha256sum --check "$CODE/runner.sha256"
sha256sum --check "$ROOT/run_metadata/workflow.sha256"
exec 9> "$LOC/run.lock"
flock -x 9
if [[ -f "$LOC/execution.complete" && -f "$LOC/susie/success" ]]; then
    echo 'Original job completed; preserving its results.'
    exit 0
fi
[[ -s "$LOC/summary.tsv" && -s "$LOC/ld.ld" && -f "$LOC/finemap/success" ]]
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:?}" OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export SUSIE_STAGE_ITER=10 SUSIE_MAX_STAGES=10 MAX_CAUSAL=10 LD_REFERENCE_N=24986
unset SUSIE_RESTART_RDS SUSIE_STAGE_RESTART
/__vartfbridge__/work/software/susieR_0.14.2/bin/Rscript \
    "$CODE/run_susie_staged.R" "$ROOT/workflow/run_susie.R" \
    "$LOC/summary.tsv" "$LOC/ld.ld" "$OUT"
/__vartfbridge__/shared/software/Miniconda3/bin/python - "$LOC" "$OUT" <<'PY'
import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd

locus, out = map(Path, sys.argv[1:])
diag = pd.read_csv(out / 'diagnostics.tsv', sep='\t', dtype=str).set_index('metric')['value']
if diag['converged'].upper() != 'TRUE':
    raise SystemExit('Stage budget exhausted without convergence; outputs preserved, no completion marker')
summary = pd.read_csv(locus / 'summary.tsv', sep='\t')
pip = pd.read_csv(out / 'pip.tsv', sep='\t')
assert pip.rsid.tolist() == summary.rsid.tolist()
assert np.isfinite(pip.pip).all() and pip.pip.between(0, 1).all()
assert (out / 'fit.rds').is_file() and (out / 'credible_sets.tsv').is_file()
(out / 'success').write_text('Converged without refinement; scientific QC still required\n')
old = locus / 'susie'
if old.exists() or old.is_symlink():
    backup = locus / ('susie_before_staged_' + os.environ['SLURM_JOB_ID'])
    assert not backup.exists()
    old.rename(backup)
old.symlink_to(out, target_is_directory=True)
(locus / 'execution.complete').write_text('Staged unrefined SuSiE converged; FINEMAP reused; scientific QC required\n')
print('Validated staged SuSiE output linked; previous output preserved')
PY
