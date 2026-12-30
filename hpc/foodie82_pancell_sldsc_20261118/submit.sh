#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
cd "$root"
export PATH="/__vartfbridge__/slurm:$PATH"
[[ ! -e jobs.tsv ]]
python3 - <<'PY'
import json
from pathlib import Path
r=json.loads(Path('inventory.json').read_text())
assert r['expected']==3444 and r['new_regressions']==1050 and r['new_sumstats']==25
PY
active=$(squeue -u "$USER" -r -h -o '%q' | awk '$1=="normal"{n++} END{print n+0}')
[[ "$active" -le 160 ]] || { echo "Insufficient headroom while reserving at least 10 normal QoS slots" >&2; exit 1; }
workflow=/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow
map=/__vartfbridge__/ldsc/gwas_munged_28_biomarkers_rmMHC_20260901/hm3_hg38_coordinate_alleles.tsv
[[ -s "$map" ]]
printf 'stage\tjob_id\ttasks\tconcurrency\tdependency\n' > jobs.tsv
prep=$(sbatch --parsable -J foodie82_munge -p cpu1,cpu2 -c 2 --mem=12G -t 04:00:00 \
    --array=0-24%4 -o "$root/logs/munge_%A_%a.out" -e "$root/logs/munge_%A_%a.err" \
    "$workflow/prepare_regenie_biomarker_sumstats.sh" "$root/prep_tasks.tsv" "$map")
printf 'munge\t%s\t25\t4\t\n' "$prep" >> jobs.tsv
qc=$(sbatch --parsable -J foodie82_sumstats_qc -p cpu1,cpu2 -c 1 --mem=4G -t 00:40:00 \
    --dependency="afterok:$prep" --kill-on-invalid-dep=yes \
    -o "$root/logs/sumstats_qc_%j.out" -e "$root/logs/sumstats_qc_%j.err" \
    --wrap="PYTHONDONTWRITEBYTECODE=1 python3 '$root/validate_sumstats.py' '$root'")
printf 'sumstats_qc\t%s\t25_files\t1\tafterok:%s\n' "$qc" "$prep" >> jobs.tsv
fits=$(sbatch --parsable -J foodie82_sldsc -p cpu1,cpu2 -c 2 --mem=88G -t 03:00:00 \
    --array=0-104%24 --dependency="afterok:$qc" --kill-on-invalid-dep=yes \
    -o "$root/logs/sldsc_%A_%a.out" -e "$root/logs/sldsc_%A_%a.err" \
    "$root/grouped.sbatch" "$root" "$root/tasks_missing.tsv")
printf 'sldsc\t%s\t1050_in_105_groups\t24\tafterok:%s\n' "$fits" "$qc" >> jobs.tsv
collector=$(sbatch --parsable -J foodie82_collect -p cpu1,cpu2 -c 1 --mem=6G -t 00:40:00 \
    --dependency="afterany:$fits" -o "$root/logs/collect_%j.out" -e "$root/logs/collect_%j.err" \
    --wrap="PYTHONDONTWRITEBYTECODE=1 python3 '$root/collect.py' '$root'")
printf 'collect\t%s\t1\t1\tafterany:%s\n' "$collector" "$fits" >> jobs.tsv
cat jobs.tsv
