#!/usr/bin/env python3
"""Resume significant-first annotation with longer transient-transfer recovery."""

import importlib.util
from pathlib import Path
import subprocess
import time

PRIORITY = Path(__file__).with_name("run_erythroid14_priority.py")
spec = importlib.util.spec_from_file_location("priority_runner", PRIORITY)
priority = importlib.util.module_from_spec(spec)
spec.loader.exec_module(priority)

# Only transport errors are retried here; checksums and annotation errors fail.
TRANSIENT_CURL_CODES = {5, 6, 7, 18, 28, 35, 52, 55, 56}
MAX_RECOVERY_ATTEMPTS = 24


class ResilientRun(priority.PriorityRun):
    def __init__(self, args):
        super().__init__(args)
        priority.annotation.checkpoint(self.root / "transfer_retry_policy", {
            "wrapper_sha256": priority.base.sha256(__file__),
            "priority_driver_sha256": priority.base.sha256(PRIORITY),
            "transient_curl_codes": sorted(TRANSIENT_CURL_CODES),
            "max_recovery_attempts": MAX_RECOVERY_ATTEMPTS,
            "initial_wait_seconds": 300, "maximum_wait_seconds": 3600,
        })
        self.state["transfer_retry_policy"] = "../transfer_retry_policy/config.json"

    def gpn(self):
        for attempt in range(MAX_RECOVERY_ATTEMPTS + 1):
            try:
                return super().gpn()
            except subprocess.CalledProcessError as error:
                if (not isinstance(error.cmd, (list, tuple)) or not error.cmd
                        or Path(error.cmd[0]).name != "curl"
                        or error.returncode not in TRANSIENT_CURL_CODES
                        or attempt == MAX_RECOVERY_ATTEMPTS):
                    raise
                pause = min(300 * 2**attempt, 3600)
                self.status("gpn", "waiting for transient download recovery",
                            recovery_attempt=attempt + 1, retry_after_seconds=pause,
                            retry_at=time.time() + pause, curl_exit_code=error.returncode)
                time.sleep(pause)


if __name__ == "__main__":
    priority.PriorityRun = ResilientRun
    priority.main()
