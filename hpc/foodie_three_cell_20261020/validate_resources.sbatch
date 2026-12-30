#!/usr/bin/env bash
#SBATCH --job-name=foodie_3cell_validate
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
set -euo pipefail
: "${RUN_ROOT:?Set RUN_ROOT}"
export PYTHONUNBUFFERED=1
cd "$RUN_ROOT"
sha256sum -c config/recovery_v2.sha256
echo "Waiting for the complete, checksummed public-download receipt"
DEADLINE=$((SECONDS + 1800))
until /usr/bin/python3 -c 'import json,sys; d=json.load(open(sys.argv[1])); assert len(d)==10' \
    "$RUN_ROOT/resources_v2/results/verified_downloads.json" 2>/dev/null; do
    if (( SECONDS >= DEADLINE )); then
        echo "Download receipt unavailable after 30 minutes; inspect download_v2 logs" >&2
        exit 1
    fi
    sleep 10
done
/usr/bin/python3 code/prepare_resources_v2.py \
    --root "$RUN_ROOT/resources_v2" --manifest "$RUN_ROOT/config/downloads.tsv" \
    --validate-only
