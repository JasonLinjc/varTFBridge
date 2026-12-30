#!/usr/bin/env bash
set -euo pipefail
cd "$1"
test ! -e submission_supplement.tsv
b0=$(awk -F '\t' '$1=="pan21_sldsc_0" {print $2}' submission.tsv)
b2=$(awk -F '\t' '$1=="pan21_sldsc_2" {print $2}' submission.tsv)
p0=$(awk -F '\t' '$1=="pan21_blood_pilot" {print $2}' submission.tsv)
p1=$(awk -F '\t' '$1=="pan21_bio_pilot" {print $2}' submission.tsv)
for job in "$b0" "$b2" "$p0" "$p1"; do [[ "$job" =~ ^[0-9]+$ ]]; done
test -z "$(awk -F '\t' '$1=="pan21_sldsc_1" {print $2}' submission.tsv)"
partition=cpu_short,hygon,cpu2
dep="afterok:$p0:$p1"
b1=$(sbatch --parsable --partition="$partition" -c 2 --mem=88G -t 02:50:00 \
    -J pan21_sldsc_1g --array='0-249%47' --dependency="$dep" --kill-on-invalid-dep=yes \
    --output="$PWD/logs/%A_%a.out" --error="$PWD/logs/%A_%a.err" grouped.sbatch "$PWD" batch_01.tsv)
printf 'stage\tjob_id\tarray\tdependency\n' > submission_supplement.tsv
printf 'pan21_sldsc_1g\t%s\t0-249%%47\t%s\n' "$b1" "$dep" >> submission_supplement.tsv
dep="afterany:$p0:$p1:$b0:$b1:$b2"
collect=$(sbatch --parsable -p "$partition" --mem=4G -c 1 -t 00:40:00 -J pan21_sldsc_collect \
    --dependency="$dep" --output="$PWD/logs/collect_%j.out" --error="$PWD/logs/collect_%j.err" \
    --wrap='PYTHONDONTWRITEBYTECODE=1 python3 collect.py "$PWD" "$PWD/collection"')
printf 'collect\t%s\t\t%s\n' "$collect" "$dep" >> submission_supplement.tsv
cat submission_supplement.tsv
