#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
pilot=${2:?}
cd "$root"
exec 9>submit.lock
flock -n 9
sha256sum -c workflow.sha256
slurm=/__vartfbridge__/slurm
py=/__vartfbridge__/shared/software/Miniconda3/bin/python
export PYTHONDONTWRITEBYTECODE=1
[[ ! -e jobs.tsv ]]
printf 'stage\tjob_id\tdependency\tarray\tcores\tmemory\twalltime\tsubmitted_at\n' > jobs.tsv
record() {
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$@" "$(date -Is)" >> jobs.tsv
}
record freeze "${FREEZE_JOB_ID:?Set the completed freeze job ID}" '' '' 8 4G 00:20:00
record pilot "$pilot" '' '0-5%6' 8 64G 21:00:00
gate=$("$slurm/sbatch" --parsable -p cpu1,cpu2 -t 00:30:00 -c 1 --mem=4G --no-requeue \
    -J foodie82_gate -o "$root/logs/gate.%j.log" --dependency="afterany:$pilot" \
    --wrap="$py -u $root/workflow/collect.py $root pilot")
gate=${gate%%;*}
record pilot_gate "$gate" "afterany:$pilot" '' 1 4G 00:30:00
ids=()
for i in {0..7}; do
    printf -v batch 'batch_%02d.tsv' "$i"
    if (( i < 2 )); then
        dependency="afterok:$gate"
    else
        dependency="afterany:${ids[i-2]}"
    fi
    array="0-$(($(wc -l < "$batch")-2))%24"
    id=$("$slurm/sbatch" --parsable -p cpu1,cpu2 -t 5-00:00:00 -c 8 --mem=64G --no-requeue \
        --dependency="$dependency" --kill-on-invalid-dep=yes --array="$array" \
        -J "foodie82_b$i" -o "$root/logs/b$i.%A_%a.log" "$root/workflow/worker.sbatch" "$root" "$batch")
    id=${id%%;*}
    ids+=("$id")
    record "batch_$i" "$id" "$dependency" "$array" 8 64G 5-00:00:00
done
deps=$(IFS=:; echo "${ids[*]}")
collector=$("$slurm/sbatch" --parsable -p cpu1,cpu2 -t 12:00:00 -c 2 --mem=12G --no-requeue \
    --dependency="afterany:$deps" -J foodie82_collect -o "$root/logs/collect.%j.log" \
    --wrap="$py -u $root/workflow/collect.py $root full")
collector=${collector%%;*}
record collection_and_footprint_screen "$collector" "afterany:$deps" '' 2 12G 12:00:00
cat jobs.tsv
