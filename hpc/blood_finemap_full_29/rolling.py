#!/usr/bin/env python3
"""Submit one bounded array at a time, with a dependency-driven successor."""
import argparse
import csv
import fcntl
import getpass
import hashlib
import json
import shlex
import subprocess
from pathlib import Path

from prepare import MANIFEST, write_tsv

SLURM = Path("/__vartfbridge__/slurm")
TERMINAL = {"COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY",
            "NODE_FAIL", "PREEMPTED", "BOOT_FAIL", "DEADLINE", "REVOKED"}


def save(path, state):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(state, indent=2) + "\n")
    tmp.replace(path)


def job_finished(job):
    queued = subprocess.check_output(
        [str(SLURM / "squeue"), "-h", "-r", "-u", getpass.getuser(), "-o", "%F %T"], text=True)
    if any(line.split()[0] == job for line in queued.splitlines() if line.strip()):
        return False
    accounting = subprocess.check_output(
        [str(SLURM / "sacct"), "-X", "-n", "-P", "-j", job, "--format=State"], text=True)
    states = [s.split("|")[0].split()[0].rstrip("+")
              for s in accounting.splitlines() if s.strip()]
    if not states:
        raise RuntimeError(f"No accounting record for {job}; refusing to assume completion")
    if not all(s in TERMINAL for s in states):
        raise RuntimeError(f"Nonterminal accounting states for {job}: {set(states)}")
    return True


def initialize(root, batch_size):
    if not 1 <= batch_size <= 128:
        raise ValueError("Batch size must be 1–128")
    meta = root / "run_metadata"
    path = meta / "rolling_state.json"
    plan = meta / "rolling_loci.tsv"
    if path.exists():
        state = json.loads(path.read_text())
    else:
        quarantine_path = meta / "smoke_quarantine.tsv"
        quarantined = set()
        if quarantine_path.exists():
            with quarantine_path.open() as handle:
                quarantined = {r["locus_id"] for r in csv.DictReader(handle, delimiter="\t")}
        with (meta / "all_loci.tsv").open() as handle:
            rows = [r for r in csv.DictReader(handle, delimiter="\t")
                    if 50 <= int(r["n_variants_raw"]) <= 30000 and r["locus_id"] not in quarantined]
        if not rows:
            raise RuntimeError("No eligible loci")
        for i, row in enumerate(rows):
            row["task_id"] = i
        write_tsv(plan, rows, MANIFEST)
        state = dict(version=1, batch_size=batch_size, next_offset=0, active_job=None,
                     controller_job=None, completed_batches=[], total_loci=len(rows),
                     quarantined_loci=sorted(quarantined),
                     plan_sha256=hashlib.sha256(plan.read_bytes()).hexdigest())
        save(path, state)
    if hashlib.sha256(plan.read_bytes()).hexdigest() != state["plan_sha256"]:
        raise RuntimeError("Rolling plan changed after submission")
    with plan.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return path, state, rows


def advance(root, script_dir, batch_size=128, after_job=None):
    # Retain the original execution/convergence gate. Scientific review flags
    # remain attached to individual outputs and are not erased by dispatch.
    gate = root / "run_metadata/validated_smoke_loci.tsv"
    if not gate.exists():
        gate = root / "run_metadata/smoke_loci.tsv"
    subprocess.check_call(["python3", str(script_dir / "collect.py"), "--root", str(root),
                           "--validate-manifest", str(gate)])
    path, state, rows = initialize(root, batch_size)
    journal = root / "run_metadata/rolling_jobs.tsv"

    def launch(stage, options, payload, count):
        cmd = [str(SLURM / "sbatch"), "--parsable", "--partition=cpu2",
               f"--job-name=b29_{stage}", f"--chdir={root}",
               f"--output={root}/logs/{stage}_%A_%a.log"] + options + payload
        job = subprocess.check_output(cmd, text=True).strip()
        if not job.isdigit():
            raise RuntimeError(f"Unexpected submission response: {job}")
        fresh = not journal.exists()
        with journal.open("a") as handle:
            if fresh:
                handle.write("stage\tjob_id\tloci\n")
            handle.write(f"{stage}\t{job}\t{count}\n")
        print(stage, job, count, flush=True)
        return job

    if after_job is not None and state["active_job"] != after_job:
        print("Stale successor; no action", flush=True)
        return
    if state["active_job"]:
        if not job_finished(state["active_job"]):
            # Re-entry while the batch is live must not launch a second array.
            # If the successor was not submitted, repair only that dependency.
            if state["controller_job"] is not None:
                print("Batch and successor already submitted; no action", flush=True)
                return
        else:
            state["completed_batches"].append(state["active_job"])
            state["active_job"] = None
            state["controller_job"] = None
            save(path, state)
    if state["active_job"] is None:
        start = state["next_offset"]
        if start >= len(rows):
            subprocess.check_call(["python3", str(script_dir / "collect.py"), "--root", str(root)])
            state["collection_complete"] = True
            save(path, state)
            print("All batches attempted; inspect collected QC and failures before release")
            return
        batch = [dict(r, task_id=i) for i, r in enumerate(rows[start:start+state["batch_size"]])]
        manifest = root / "run_metadata" / f"rolling_{start:05d}.tsv"
        write_tsv(manifest, batch, MANIFEST)
        job = launch(f"roll{start:05d}",
                     [f"--array=0-{len(batch)-1}%16", "--cpus-per-task=8", "--mem=128G", "--time=72:00:00"],
                     [str(script_dir / "run_locus.sh"), str(manifest), str(root), str(script_dir)], len(batch))
        state.update(active_job=job, next_offset=start+len(batch), controller_job=None)
        save(path, state)
    active = state["active_job"]
    command = shlex.join(["python3", str(script_dir / "rolling.py"), "--root", str(root), "--after-job", active])
    controller = launch("roll_next",
                        [f"--dependency=afterany:{active}", "--cpus-per-task=1", "--mem=8G", "--time=04:00:00"],
                        [f"--wrap={command}"], 0)
    state["controller_job"] = controller
    save(path, state)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--after-job")
    args = parser.parse_args()
    with (args.root / "run_metadata/rolling.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        advance(args.root, Path(__file__).resolve().parent, args.batch_size, args.after_job)


if __name__ == "__main__":
    main()
