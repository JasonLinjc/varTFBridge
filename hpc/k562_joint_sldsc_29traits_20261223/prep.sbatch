#!/usr/bin/env bash
set -euo pipefail
ROOT="${1:?}"
export PYTHONDONTWRITEBYTECODE=1
python3 "$ROOT/build_joint_annots.py" --root "$ROOT"
