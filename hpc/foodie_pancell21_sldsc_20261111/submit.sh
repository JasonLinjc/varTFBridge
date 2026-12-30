#!/usr/bin/env bash
set -euo pipefail
cd "$1"
test ! -e submission.tsv
partition="${SLURM_PARTITIONS:-cpu_short,hygon,cpu2}"
cpus="${SLURM_CPUS:-2}"
memory="${SLURM_MEMORY:-88G}"
config=(--parsable --partition="$partition" --cpus-per-task="$cpus" --mem="$memory" --time=01:10:00
        --output="$PWD/logs/%A_%a.out" --error="$PWD/logs/%A_%a.err")
printf 'stage\tjob_id\tarray\tdependency\n' > submission.tsv
submit() {
    local stage="$1" batch="$2" array="$3" dependency="$4"
    local job script="${5:-regression.sbatch}"
    local opts=()
    if [[ -n "$dependency" ]]; then
        opts+=(--dependency="$dependency" --kill-on-invalid-dep=yes)
    fi
    job=$(sbatch "${config[@]}" "${opts[@]}" --job-name="$stage" --array="$array" "$script" "$PWD" "$batch") || return
    printf '%s\t%s\t%s\t%s\n' "$stage" "$job" "$array" "$dependency" >> submission.tsv
    printf '%s' "$job"
}
[[ "$(wc -l < batch_00.tsv)" -eq 1001 && "$(wc -l < batch_01.tsv)" -eq 1001 ]]
[[ "$(wc -l < batch_02.tsv)" -eq 166 ]]
[[ "$(sed -n '2p' batch_00.tsv | cut -f2)" == blood29 ]]
[[ "$(sed -n '75p' batch_01.tsv | cut -f2)" == biochemical28 ]]

blood=$(submit pan21_blood_pilot batch_00.tsv 0 '')
biochem=$(submit pan21_bio_pilot batch_01.tsv 73 '')
a=$(submit pan21_sldsc_0 batch_00.tsv '1-999%47' "afterok:$blood:$biochem")
b=$(submit pan21_sldsc_1g batch_01.tsv '0-249%47' "afterok:$blood:$biochem" grouped.sbatch)
c=$(submit pan21_sldsc_2 batch_02.tsv '0-164%30' "afterok:$blood:$biochem")
dep="afterany:$blood:$biochem:$a:$b:$c"
collect=$(sbatch --parsable -p "$partition" --mem=4G -c 1 -t 00:40:00 -J pan21_sldsc_collect \
    --dependency="$dep" --output="$PWD/logs/collect_%j.out" --error="$PWD/logs/collect_%j.err" \
    --wrap='PYTHONDONTWRITEBYTECODE=1 python3 collect.py "$PWD" "$PWD/collection"')
printf 'collect\t%s\t\t%s\n' "$collect" "$dep" >> submission.tsv
cat submission.tsv
