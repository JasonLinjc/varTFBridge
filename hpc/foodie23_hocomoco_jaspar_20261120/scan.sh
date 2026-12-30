#!/bin/bash
set -euo pipefail
FIMO=../rs13066793_rs548069293_liver_followup_20261113/fimo_container.sh
case "$SLURM_ARRAY_TASK_ID" in
  0|1|2|3)
    LIB=hoco
    if [[ "$SLURM_ARRAY_TASK_ID" -ge 2 ]]; then LIB=jaspar; fi
    if ((SLURM_ARRAY_TASK_ID % 2 == 0)); then
      INPUT=regions; THRESH=0.000010000000001
    else
      INPUT=central; THRESH=0.051
    fi
    bash "$FIMO" --text --thresh "$THRESH" "$LIB.meme" "$INPUT.fa" | gzip -c > "$LIB.$INPUT.tsv.gz"
    ;;
  *)
    W=$((SLURM_ARRAY_TASK_ID-4))
    if [[ -f j"$W".meme ]]; then
      bash "$FIMO" --text --thresh 0.002 j"$W".meme words"$W".fa | gzip -c > "floor$W.tsv.gz"
    fi
    ;;
esac
