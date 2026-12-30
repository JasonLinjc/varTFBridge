#!/usr/bin/env python3
"""Use the existing fit entry point with a cache-enabled LD stage."""
import os
import subprocess
import sys
from pathlib import Path

root, stage, batch = sys.argv[1:]
root = Path(root)
here = Path(__file__).resolve().parent
sys.path.insert(0, str(root / "workflow"))
from launch import rows, write
from prepare_mch import MANIFEST

row = rows(root / f"{batch}.tsv")[int(os.environ["SLURM_ARRAY_TASK_ID"])]
directory = root / "traits" / row["trait"]
manifest = directory / "manifests" / f"fit_{row['index']}.tsv"
record = {k: row[k] for k in MANIFEST if k != "task_id"}
write(manifest, [dict(task_id=0, **record)], MANIFEST)
env = dict(os.environ, SLURM_ARRAY_TASK_ID="0")
subprocess.run(["bash", str(here / "locus.sh"), str(directory), str(manifest)], env=env, check=True)
