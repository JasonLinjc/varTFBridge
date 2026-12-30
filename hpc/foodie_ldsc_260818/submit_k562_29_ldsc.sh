#!/usr/bin/env bash
set -euo pipefail

export TARGET_CELL=K562
export SLURM_PARTITION="${SLURM_PARTITION:-cpu1}"
exec bash "$(dirname "$0")/submit_gm12878_29_ldsc.sh"
