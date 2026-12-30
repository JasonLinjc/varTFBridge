#!/usr/bin/env python3
"""Recover both GPN transport errors and Atlas SDK timeouts on saved queues."""

import importlib.util
from pathlib import Path
import subprocess
import time

import polars as pl

PARENT = Path(__file__).with_name("run_erythroid14_resilient.py")
spec = importlib.util.spec_from_file_location("resilient", PARENT)
resilient = importlib.util.module_from_spec(spec)
spec.loader.exec_module(resilient)
priority = resilient.priority
ADAPTER = Path(__file__).with_name("atlas_resilient.py")


class RecoveryRun(resilient.ResilientRun):
    def __init__(self, args):
        super().__init__(args)
        priority.annotation.checkpoint(self.root / "atlas_retry_policy", {
            "wrapper_sha256": priority.base.sha256(__file__),
            "adapter_sha256": priority.base.sha256(ADAPTER),
            "parent_sha256": priority.base.sha256(PARENT),
            "retryable_exit_code": 75, "max_recovery_attempts": 24,
            "initial_wait_seconds": 300, "maximum_wait_seconds": 3600,
            "note": "Same scoring, metadata validation, pacing and queue identities; expanded timeout recovery.",
        })
        self.state["atlas_retry_policy"] = "../atlas_retry_policy/config.json"

    def atlas(self):
        for phase in ("priority", "remaining"):
            count = pl.scan_parquet(self.queues / f"{phase}.parquet").select(pl.len()).collect().item()
            if count:
                command = [self.args.api_python, str(ADAPTER),
                           "--variants", str(self.queues / f"{phase}.parquet"),
                           "--scorers", *priority.SCORERS, "--api-key-file", self.args.api_key_file,
                           "--output", str(self.root / f"atlas_{phase}"),
                           "--batch-size", "1000", "--workers", str(self.args.atlas_workers)]
                for attempt in range(25):
                    self.status("atlas", "running", phase=phase, queued_variants=count,
                                recovery_attempt=attempt)
                    try:
                        with (self.logs / f"atlas_{phase}.log").open("a") as log:
                            subprocess.run(command, check=True, cwd=priority.REPO, env=self.env,
                                           stdout=log, stderr=log)
                        break
                    except subprocess.CalledProcessError as error:
                        if error.returncode != 75 or attempt == 24:
                            raise
                        pause = min(300 * 2**attempt, 3600)
                        self.status("atlas", "waiting for transient API recovery", phase=phase,
                                    retry_after_seconds=pause, retry_at=time.time() + pause)
                        time.sleep(pause)
            self.check_metadata()
            self.compact_phase(phase)
            if phase == "priority":
                priority.annotation.write_json(self.control / "priority_atlas_complete.json", {"phase": phase})
                self.export_priority()
        self.status("atlas", "complete")


if __name__ == "__main__":
    priority.PriorityRun = RecoveryRun
    priority.main()
