#!/usr/bin/env bash
set -euo pipefail
ROOT="${1:?}"
export PYTHONDONTWRITEBYTECODE=1
python3 "$ROOT/collect_joint_sldsc.py" --root "$ROOT"
