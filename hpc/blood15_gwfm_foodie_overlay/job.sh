#!/bin/bash
set -euo pipefail
cd "$1"
codes=(Basophill EP Eosinophill Lymphocyte MP Monocyte NP WBC)
/__vartfbridge__/shared/software/Miniconda3/bin/python overlay.py "${codes[$SLURM_ARRAY_TASK_ID]}"
