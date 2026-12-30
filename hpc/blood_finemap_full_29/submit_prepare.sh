#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
OUTPUT_ROOT=${1:?output root required}
TRAITS=${2:?29-trait manifest required}
SBATCH=/__vartfbridge__/slurm/sbatch
mkdir -p "$OUTPUT_ROOT/logs" "$OUTPUT_ROOT/run_metadata"
[[ ! -e "$OUTPUT_ROOT/run_metadata/preparation_jobs.tsv" ]] || { echo "Already submitted; inspect recorded jobs before recovery" >&2; exit 1; }
python3 - "$SCRIPT_DIR/source_provenance.json" "$TRAITS" <<'PY'
import csv, json, sys
audit=json.load(open(sys.argv[1]))
traits=list(csv.DictReader(open(sys.argv[2]), delimiter='\t'))
assert len(traits)==len(audit)==29
assert {x['trait'] for x in traits}=={x['trait'] for x in audit}
assert all(x['passed'] and x['initial_n']==[408112] for x in audit)
PY
cp "$TRAITS" "$OUTPUT_ROOT/run_metadata/traits_29.tsv"
cp "$SCRIPT_DIR/source_provenance.json" "$OUTPUT_ROOT/run_metadata/source_provenance.json"
FREQ_JOB=$("$SBATCH" --parsable --partition=cpu2 --job-name=b29_frequency \
    --array=1-22%8 --cpus-per-task=4 --mem=32G --time=08:00:00 \
    --chdir="$OUTPUT_ROOT" --output="$OUTPUT_ROOT/logs/frequency_%A_%a.log" \
    "$SCRIPT_DIR/frequencies.sh" "$OUTPUT_ROOT")
printf 'stage\tjob_id\nfrequency\t%s\n' "$FREQ_JOB" > "$OUTPUT_ROOT/run_metadata/preparation_jobs.tsv"
REF_JOB=$("$SBATCH" --parsable --partition=cpu2 --job-name=b29_reference \
    --dependency="afterok:$FREQ_JOB" --cpus-per-task=2 --mem=64G --time=04:00:00 \
    --chdir="$OUTPUT_ROOT" --output="$OUTPUT_ROOT/logs/reference_%j.log" \
    --wrap="python3 '$SCRIPT_DIR/prepare.py' reference --root '$OUTPUT_ROOT'")
printf 'reference\t%s\n' "$REF_JOB" >> "$OUTPUT_ROOT/run_metadata/preparation_jobs.tsv"
PREP_JOB=$("$SBATCH" --parsable --partition=cpu2 --job-name=b29_prepare \
    --dependency="afterok:$REF_JOB" --array=0-28%8 --cpus-per-task=2 --mem=64G --time=12:00:00 \
    --chdir="$OUTPUT_ROOT" --output="$OUTPUT_ROOT/logs/prepare_%A_%a.log" \
    "$SCRIPT_DIR/prepare_task.sh" "$SCRIPT_DIR" "$OUTPUT_ROOT" "$OUTPUT_ROOT/run_metadata/traits_29.tsv")
printf 'prepare\t%s\n' "$PREP_JOB" >> "$OUTPUT_ROOT/run_metadata/preparation_jobs.tsv"
cat "$OUTPUT_ROOT/run_metadata/preparation_jobs.tsv"
