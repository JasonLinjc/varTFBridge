#!/usr/bin/env python3
"""Run one process with periodic read-only Linux CPU/memory observations."""
import argparse
import json
import os
from pathlib import Path
import signal
import subprocess
import time


def sample(pid):
    proc = Path("/proc") / str(pid)
    raw = (proc / "stat").read_text()
    fields = raw[raw.rfind(")") + 2:].split()
    status = dict(line.split(":", 1) for line in (proc / "status").read_text().splitlines() if ":" in line)
    return dict(cpu_seconds=(int(fields[11]) + int(fields[12])) / os.sysconf("SC_CLK_TCK"),
                rss_kb=int(status["VmRSS"].split()[0]), threads=int(status["Threads"]),
                allowed_cpus=status["Cpus_allowed_list"].strip())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--log", type=Path, required=True)
    p.add_argument("--min-cpus", type=int, choices=[32, 64], default=32)
    p.add_argument("command", nargs=argparse.REMAINDER)
    args = p.parse_args()
    command = args.command[1:] if args.command and args.command[0] == "--" else args.command
    if not command:
        p.error("Missing command")
    affinity = sorted(os.sched_getaffinity(0))
    if len(affinity) < args.min_cpus:
        raise RuntimeError(f"Worker has only {len(affinity)} allowed CPUs")
    print(f"Worker affinity before GCTB: {affinity}", flush=True)
    child = subprocess.Popen(command)
    def forward(sig, frame):
        if child.poll() is None:
            child.send_signal(sig)
    signal.signal(signal.SIGTERM, forward)
    signal.signal(signal.SIGINT, forward)
    start = last_time = time.monotonic()
    last_cpu = 0.0
    with args.log.open("x") as out:
        while child.poll() is None:
            try:
                row = sample(child.pid)
                now = time.monotonic()
                row.update(utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                           elapsed_seconds=round(now - start, 1),
                           interval_cpu_cores=round((row["cpu_seconds"] - last_cpu) / max(now - last_time, .001), 2))
                last_time, last_cpu = now, row["cpu_seconds"]
                out.write(json.dumps(row) + "\n")
                out.flush()
            except (FileNotFoundError, ProcessLookupError, KeyError):
                pass
            try:
                child.wait(timeout=60)
            except subprocess.TimeoutExpired:
                continue
        out.write(json.dumps(dict(event="exit", returncode=child.returncode)) + "\n")
    raise SystemExit(child.returncode)


if __name__ == "__main__":
    main()
