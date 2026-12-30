#!/usr/bin/env python3
"""Bounded, continuously refilled stage jobs; fail closed on ambiguous submission.

Only the not-yet-dispatched suffix of the frozen rolling plan is migrated.
Already dispatched work remains owned by the original scheduler's jobs.
"""
import argparse
import csv
import fcntl
import getpass
import hashlib
import json
from pathlib import Path
import subprocess
import time

from rolling import SLURM, TERMINAL, save

STAGES = ("ld", "susie", "finemap")
ROLE_CAP = {"ld": 8, "susie": 16, "finemap": 16}


def read_rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fingerprint(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def resource_memory(n):
    return 64 if n <= 5000 else 128 if n <= 15000 else 256


def marker(root, locus, stage):
    loc = root / "loci" / locus
    if stage == "ld":
        paths = [loc / "ld_prepared.success", loc / "summary.tsv",
                 loc / "ld.ld", loc / "finemap/master"]
    else:
        paths = [loc / stage / "success", loc / stage /
                 ("pip.tsv" if stage == "susie" else "output.snp")]
    return all(p.is_file() and p.stat().st_size > 0 for p in paths)


def queue():
    out = subprocess.check_output([str(SLURM / "squeue"), "-h", "-r", "-u",
                                   getpass.getuser(), "-o", "%i|%F|%T"], text=True)
    return [line.split("|") for line in out.splitlines() if line.strip()]


def terminal_state(job):
    out = subprocess.check_output([str(SLURM / "sacct"), "-X", "-n", "-P",
                                   "-j", job, "--format=State"], text=True)
    states = [s.split("|")[0].split()[0].rstrip("+")
              for s in out.splitlines() if s.strip()]
    if not states or not all(s in TERMINAL for s in states):
        return None  # Accounting lag is not permission to resubmit.
    return "COMPLETED" if all(s == "COMPLETED" for s in states) else ";".join(sorted(set(states)))


def candidates(root, rows, jobs):
    """Methods first, with independent failure handling; never auto-retry."""
    ready, ld = [], []
    for row in rows:
        locus = row["locus_id"]
        if marker(root, locus, "susie") and marker(root, locus, "finemap"):
            continue
        ld_key = locus + ":ld"
        ld_record = jobs.get(ld_key)
        if ld_record:
            ld_ok = ld_record.get("state") == "COMPLETED" and marker(root, locus, "ld")
        else:
            ld_ok = marker(root, locus, "ld")
        if ld_ok:
            for stage in ("susie", "finemap"):
                if locus + ":" + stage not in jobs and not marker(root, locus, stage):
                    ready.append((row, stage))
        elif ld_key not in jobs:
            ld.append((row, "ld"))
    return ready + ld


def check_suffix(root, rows):
    for row in rows:
        locus = row["locus_id"]
        # Smoke-test loci can occur later in the genomic plan. Reuse their
        # completed outputs; they were already checked by the release gate.
        if marker(root, locus, "susie") and marker(root, locus, "finemap"):
            continue
        loc = root / "loci" / locus
        for stage, artifact in (("susie", "fit.rds"), ("finemap", "output.snp")):
            if (loc / stage / artifact).exists():
                raise RuntimeError(f"Unexpected partial output in migration suffix: {loc}")


def tick(root, script_dir, submit=True, limit=None):
    path = root / "run_metadata/streaming_state.json"
    state = json.loads(path.read_text())
    if state["phase"] != "active":
        raise RuntimeError("Migration not active; inspect before recovery")
    plan = root / "run_metadata/rolling_loci.tsv"
    if fingerprint(plan) != state["plan_sha256"]:
        raise RuntimeError("Plan changed")
    for name, digest in state["script_hashes"].items():
        if fingerprint(script_dir / name) != digest:
            raise RuntimeError(f"Frozen workflow changed: {name}")
    rows = read_rows(plan)[state["offset"]:]
    queued = queue()
    active_ids = {r[0] for r in queued}
    legacy = sum(r[1] == state["legacy_array"] for r in queued)
    jobs = state["jobs"]
    for key, record in jobs.items():
        if record["state"] == "SUBMITTING":
            raise RuntimeError(f"Ambiguous previous submission {key}; reconcile scheduler before retry")
        if record["state"] in ("SUBMITTED", "RUNNING"):
            if record["job_id"] in active_ids:
                record["state"] = "RUNNING"
            else:
                terminal = terminal_state(record["job_id"])
                if terminal:
                    locus, stage = key.rsplit(":", 1)
                    record["state"] = terminal if terminal != "COMPLETED" or marker(root, locus, stage) else "FAILED_MISSING_OUTPUT"
                    if record["state"] != "COMPLETED":
                        (root / "status" / (locus + ".failed")).write_text(
                            f"{stage}: {record['state']}; preserved for explicit recovery\n")
    active = [r for r in jobs.values() if r["state"] in ("SUBMITTED", "RUNNING")]
    role_counts = {s: sum(r["stage"] == s for r in active) for s in STAGES}
    available = max(0, state["max_jobs"] - legacy - len(active))
    if limit is not None:
        available = min(available, limit)
    selected = []
    for row, stage in candidates(root, rows, jobs):
        if len(selected) >= available:
            break
        if role_counts[stage] >= ROLE_CAP[stage]:
            continue
        selected.append((row, stage))
        role_counts[stage] += 1
    save(path, state)
    if submit:
        for row, stage in selected:
            key = row["locus_id"] + ":" + stage
            name = f"b29s_{row['task_id']}_{stage}"
            record = dict(state="SUBMITTING", stage=stage, name=name,
                          locus=row["locus_id"], memory_gb=resource_memory(int(row["n_variants_raw"])))
            jobs[key] = record
            save(path, state)
            cmd = [str(SLURM / "sbatch"), "--parsable", "--partition=cpu1,cpu2",
                   f"--job-name={name}", f"--chdir={root}", "--cpus-per-task=8",
                   f"--mem={record['memory_gb']}G", "--time=72:00:00",
                   f"--output={root}/logs/{name}_%j.log",
                   str(script_dir / "run_locus.sh"), str(plan), str(root), str(script_dir), stage,
                   str(row["task_id"])]
            job = subprocess.check_output(cmd, text=True).strip()
            if not job.isdigit():
                raise RuntimeError(f"Ambiguous sbatch response for {key}: {job}")
            record.update(state="SUBMITTED", job_id=job)
            save(path, state)
            print(f"submitted {key} {job}", flush=True)
    pending = candidates(root, rows, jobs)
    complete = not pending and not any(r["state"] in ("RUNNING", "SUBMITTED") for r in jobs.values()) and legacy == 0
    summary = dict(time=time.strftime("%Y-%m-%dT%H:%M:%S%z"), legacy_active=legacy,
                   active_before_submission=len(active), launched=len(selected) if submit else 0,
                   planned=[(r["locus_id"], s) for r, s in selected],
                   stages_attempted=len(jobs), execution_finished=complete,
                   failed_stages=sum(r["state"] not in ("RUNNING", "SUBMITTED", "COMPLETED") for r in jobs.values()))
    save(root / "run_metadata/streaming_progress.json", summary)
    print(json.dumps(summary), flush=True)
    return complete


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--serve", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--limit", type=int)
    a = p.parse_args()
    script_dir = Path(__file__).resolve().parent
    # Shared with the old scheduler; one dispatcher owns the transition.
    with (a.root / "run_metadata/rolling.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        while True:
            done = tick(a.root, script_dir, not a.dry_run, a.limit)
            if done:
                subprocess.check_call(["python3", str(script_dir / "collect.py"), "--root", str(a.root)])
                return
            if not a.serve or a.dry_run:
                return
            time.sleep(60)


if __name__ == "__main__":
    main()
