#!/usr/bin/env bash
#SBATCH --job-name=foodie_3cell_dnase
#SBATCH --partition=cpu2
#SBATCH --array=0-2%3
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
set -euo pipefail
: "${RUN_ROOT:?Set RUN_ROOT}"
export PYTHONUNBUFFERED=1
cd "$RUN_ROOT"
sha256sum -c config/scaffold_code.sha256
sha256sum -c config/staged.sha256
/usr/bin/python3 -c 'import json,sys; d=json.load(open(sys.argv[1])); assert d["passed_structural_checks"]' \
    resources_v2/results/resource_validation.json
case "$SLURM_ARRAY_TASK_ID" in
    0) CELL=K562; LINKS=ENCFF976OKL; ASSIGN=input/K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz ;;
    1) CELL=GM12878; LINKS=ENCFF978BWG; ASSIGN=input/GM12878.new_FOODIE_footprint_TF_motif_assignments.tsv.gz ;;
    2) CELL=HepG2; LINKS=ENCFF775WBY; ASSIGN=results/HepG2_motifs/HepG2.new_FOODIE_footprint_TF_motif_assignments.tsv.gz ;;
    *) exit 2 ;;
esac
/usr/bin/python3 code/build_foodie_regulon_scaffold.py \
    --assignments "$RUN_ROOT/$ASSIGN" \
    --re2g "$RUN_ROOT/resources_v2/input/$LINKS.bed.gz" \
    --expression "$RUN_ROOT/resources_v2/prepared/$CELL.mean.transcripts.tsv" \
    --cell "$CELL" --assembly GRCh38 \
    --out-dir "$RUN_ROOT/results/dnase_only/$CELL"
/usr/bin/python3 code/audit_foodie_regulon_scaffold.py \
    --result-dir "$RUN_ROOT/results/dnase_only/$CELL" \
    > "$RUN_ROOT/results/dnase_only/$CELL/independent_audit.json"
