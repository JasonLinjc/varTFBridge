#!/usr/bin/env bash
# Proposed native Slurm route; not submitted by writing this file.
#SBATCH --job-name=foodie_regulon
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err

set -euo pipefail
: "${REGULON_CONFIG:?Set REGULON_CONFIG to an absolute reviewed JSON config path}"
export PYTHONUNBUFFERED=1

/usr/bin/python3 - "$REGULON_CONFIG" <<'PY'
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys

config_path = Path(sys.argv[1])
if not config_path.is_absolute():
    raise ValueError("Configuration path must be absolute")
config = json.loads(config_path.read_text())
if config["assembly"] != "GRCh38" or config["cell"] != "K562":
    raise ValueError("This frozen pilot requires K562 / GRCh38")
for name in ("builder", "assignments", "re2g", "expression"):
    item = config[name]
    path = Path(item["path"])
    if not path.is_absolute() or not path.is_file():
        raise ValueError(f"Missing absolute input: {name}")
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != item["sha256"]:
        raise ValueError(f"SHA256 mismatch: {name}")
output = Path(config["output_dir"])
if not output.is_absolute() or output.exists():
    raise ValueError("Output must be a new absolute directory; never overwrite")
print(json.dumps({
    "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
    "hostname": platform.node(),
    "python": sys.version,
    "config": str(config_path),
    "config_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest(),
    "inputs_verified": True,
}, indent=2), flush=True)
subprocess.run([
    sys.executable, config["builder"]["path"],
    "--assignments", config["assignments"]["path"],
    "--re2g", config["re2g"]["path"],
    "--expression", config["expression"]["path"],
    "--cell", config["cell"], "--assembly", config["assembly"],
    "--out-dir", str(output),
], check=True)
print("Scaffold process completed; independent result QC still required.")
PY
