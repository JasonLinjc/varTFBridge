#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
old=/__vartfbridge__/work/varTFBridge/foodie82_hepg2_lipid_triangulation_20261113
py="$HOME/miniconda3/envs/alphagenome_env/bin/python"
export PYTHONPATH="$root:$old" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$py" "$root/merge.py" "$root"
mkdir "$root/motif" "$root/targets"
"$py" "$root/motif_panel.py" "$root/snapshot/footprint_hits.tsv" "$root/motif" bash "$old/fimo_container.sh" 2> "$root/logs/fimo.log"
"$py" "$root/target_panel.py" "$root/snapshot/footprint_hits.tsv" "$root/targets"
"$py" "$root/assemble.py" "$root"
