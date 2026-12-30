#!/usr/bin/env python3
"""Read annotation progress and atomically update the monitor snapshot."""

import argparse
from datetime import datetime
import json
import os
from pathlib import Path
import shutil
import time

import polars as pl
import psutil

KEYS = ["chrom", "pos", "ref", "alt"]
REPO = Path(__file__).resolve().parents[2]


def inspect(root):
    report = REPO / "reports/erythroid14_gpn_atlas_20260912/latest_status.json"
    previous = json.loads(report.read_text()) if report.exists() else {}
    state = json.loads((root / "driver_v3/status.json").read_text())
    launch = json.loads((root / "driver_launch_v3.json").read_text())
    process = {"pid": launch["supervisor_pid"], "alive": False}
    scripts = [Path(x) for x in launch["command"] if str(x).endswith(".py")]
    if len(scripts) != 1 or scripts[0].parent != Path(__file__).resolve().parent:
        raise ValueError("Unexpected annotation launch command")
    try:
        proc = psutil.Process(launch["supervisor_pid"])
        process.update(alive=proc.is_running(), status=proc.status(),
                       owned_command=str(scripts[0]) in proc.cmdline(),
                       process_group=os.getpgid(proc.pid),
                       children=[{"pid": x.pid, "name": x.name(), "status": x.status()}
                                 for x in proc.children(recursive=True)])
    except psutil.NoSuchProcess:
        pass
    phases = {}
    for phase in ("atlas", "atlas_priority", "atlas_remaining"):
        files = sorted((root / phase).glob("batch-*.parquet"))
        if not files:
            continue
        count = pl.scan_parquet(files).select(pl.struct(KEYS).n_unique()).collect().item()
        recent = files[-11:]
        elapsed = recent[-1].stat().st_mtime - recent[0].stat().st_mtime
        recent_count = (pl.scan_parquet(recent[1:]).select(pl.struct(KEYS).n_unique()).collect().item()
                        if elapsed > 0 else 0)
        phases[phase] = {
            "batches": len(files), "unique_snvs": count,
            "last_write": datetime.fromtimestamp(files[-1].stat().st_mtime).astimezone().isoformat(),
            "last_write_age_seconds": time.time() - files[-1].stat().st_mtime,
            "recent_variants_per_second": recent_count / elapsed if elapsed > 0 else None,
        }
    gpn = {}
    for model in ("P", "M", "V"):
        files = sorted((root / "gpn").glob(f"chr*/{model}/gpn_{model}_chr*.parquet"))
        gpn[model] = {
            "completed_chromosomes": len(files),
            "counts": (pl.scan_parquet(files).group_by(f"gpn_{model}_status").len().collect().to_dicts()
                       if files else []),
        }
    completion = {}
    for name in ("priority_results/status.json", "atlas_priority/complete.json",
                 "atlas_remaining/complete.json", "variant_annotations/complete.json",
                 "gpn_complete/complete.json"):
        path = root / name
        if path.exists():
            completion[name] = json.loads(path.read_text())
    transfers = [{"name": p.name, "bytes": p.stat().st_size,
                  "age_seconds": time.time() - p.stat().st_mtime}
                 for p in (root / "resource_cache").rglob("*.part")]
    queues = json.loads((root / "atlas_queues/complete.json").read_text())["counts"]
    significant = queues["significant_already_cached"] + phases.get("atlas_priority", {}).get("unique_snvs", 0)
    info = {
        "as_of": datetime.now().astimezone().isoformat(), "status": "annotation_in_progress",
        "atlas_annotated_significant_snvs": significant,
        "total_significant_snvs": queues["significant_snvs"],
        "significant_percent": 100 * significant / queues["significant_snvs"],
        "atlas_phases": phases, "gpn_completed_shards": sum(x["completed_chromosomes"] for x in gpn.values()),
        "gpn_models": gpn, "driver_state": state, "supervisor": process,
        "active_transfers": transfers, "completion_markers": completion,
        "free_disk_gib": shutil.disk_usage(root).free / 1024**3,
        "monitor": "monitor-blood-variant-annotation", "monitor_interval_minutes": 30,
        "preview_variants": previous.get("preview_variants"),
        "note": "Measured snapshot; completion markers require validation before declaring completion. No support email sent.",
    }
    notification_file = report.parent / "monitor_notifications.json"
    info["reported_milestones"] = json.loads(notification_file.read_text()) if notification_file.exists() else {}
    validation_file = report.parent / "priority_completion_validation.json"
    if validation_file.exists():
        info["priority_completion_validation"] = json.loads(validation_file.read_text())
        status_file = root / "priority_results/status.json"
        info["priority_validation_current"] = status_file.exists() and (
            status_file.stat().st_mtime_ns == info["priority_completion_validation"].get("status_file_mtime_ns")
        )
    rate = phases.get("atlas_priority", {}).get("recent_variants_per_second")
    if rate:
        info["conditional_atlas_priority_hours_remaining"] = max(0, queues["significant_snvs"] - significant) / rate / 3600
        info["conditional_eta_note"] = "Extrapolation from recent writes; excludes future downtime and GPN completion."
    temporary = report.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(info, indent=2) + "\n")
    temporary.replace(report)
    with (report.parent / "monitor_checks.jsonl").open("a") as stream:
        stream.write(json.dumps({
            "as_of": info["as_of"], "significant_atlas_snvs": significant,
            "gpn_shards": info["gpn_completed_shards"],
            "gpn_status": state["stages"].get("gpn", {}).get("status"),
            "atlas_status": state["stages"].get("atlas", {}).get("status"),
            "supervisor_alive": process["alive"], "free_disk_gib": info["free_disk_gib"],
        }) + "\n")
    summary = {k: info[k] for k in ("as_of", "atlas_annotated_significant_snvs", "significant_percent",
               "atlas_phases", "gpn_completed_shards", "supervisor", "active_transfers",
               "completion_markers", "free_disk_gib")}
    summary["stages"] = {k: state["stages"].get(k) for k in ("atlas", "gpn", "priority_export", "finalize")}
    summary["reported_milestones"] = list(info["reported_milestones"])
    summary["priority_validation_current"] = info.get("priority_validation_current", False)
    print(json.dumps(summary, indent=2))
    key = (REPO / "ALPHA_GENOME_API_KEY").read_text().strip()
    logs = sorted((root / "logs").glob("driver_v3*.log"), key=lambda p: p.stat().st_mtime)[-1:]
    logs += [root / "logs" / name for name in ("atlas_priority.log", "atlas_remaining.log")]
    for path in logs:
        if path.exists():
            with path.open("rb") as stream:
                stream.seek(max(0, path.stat().st_size - 850))
                tail = stream.read().decode(errors="replace").replace(key, "[REDACTED]")
            print(f"LOG {path.name}\n{tail}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default=str(REPO / "results/erythroid14_gpn_atlas_20260912_full"))
    inspect(Path(parser.parse_args().output).resolve())
