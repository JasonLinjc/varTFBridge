#!/usr/bin/env python3
"""Extend checkpoint-compatible recovery to temporary HTTP download failures."""

from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
import importlib.util
from pathlib import Path
import re
import subprocess
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

PARENT = Path(__file__).with_name("run_erythroid14_recovery_v2.py")
spec = importlib.util.spec_from_file_location("recovery_v2", PARENT)
parent = importlib.util.module_from_spec(spec)
spec.loader.exec_module(parent)
priority = parent.priority
TEMPORARY_HTTP = {408, 429, 500, 502, 503, 504}


def retry_after_seconds(value):
    if not value:
        return 0
    try:
        return max(0, float(value))
    except ValueError:
        try:
            when = parsedate_to_datetime(value)
            if when.tzinfo is None:
                when = when.replace(tzinfo=timezone.utc)
            return max(0, (when - datetime.now(timezone.utc)).total_seconds())
        except (TypeError, ValueError, OverflowError):
            return 0


def server_retry_delay(url):
    # An anonymous HEAD reads Retry-After; no credentials or variant data are sent.
    try:
        response = urlopen(Request(url, method="HEAD"), timeout=30)
    except HTTPError as error:
        response = error
    except (URLError, TimeoutError, OSError):
        return 0
    with response:
        return retry_after_seconds(response.headers.get("Retry-After"))


def download_http_failure(error, logs):
    if (error.returncode != 22 or not isinstance(error.cmd, (list, tuple))
            or not error.cmd or Path(error.cmd[0]).name != "curl"):
        return None
    url = str(error.cmd[-1])
    prefix = "https://huggingface.co/datasets/songlab/gpn-star-scores/resolve/" + priority.base.REVISION
    if not url.startswith(prefix + "/data/"):
        return None
    match = re.search(r"gpn-star-hg38-(p243|m447|v100)-200m/llr/llr_chr(\d+)\.parquet$", url)
    if not match:
        return None
    resource, chrom = match.groups()
    model = {name: model for model, name in priority.annotation.MODELS.items()}[resource]
    log = logs / f"download_gpn_{model}_chr{chrom}.log"
    if not log.exists():
        return None
    with log.open("rb") as stream:
        stream.seek(max(0, log.stat().st_size - 32768))
        tail = stream.read().decode(errors="replace")
    codes = re.findall(r"curl: \(22\) The requested URL returned error: (\d+)", tail)
    if not codes or int(codes[-1]) not in TEMPORARY_HTTP:
        return None
    return {"url": url, "http_status": int(codes[-1]), "model": model, "chromosome": chrom}


class HTTPRecoveryRun(parent.RecoveryRun):
    def __init__(self, args):
        super().__init__(args)
        priority.annotation.checkpoint(self.root / "http_retry_policy", {
            "wrapper_sha256": priority.base.sha256(__file__),
            "parent_sha256": priority.base.sha256(PARENT),
            "temporary_http_statuses": sorted(TEMPORARY_HTTP),
            "minimum_wait_seconds": 900, "maximum_default_wait_seconds": 3600,
            "respect_server_retry_after": True, "max_recovery_attempts": 24,
        })
        self.state["http_retry_policy"] = "../http_retry_policy/config.json"

    def gpn(self):
        for attempt in range(25):
            try:
                return super().gpn()
            except subprocess.CalledProcessError as error:
                failure = download_http_failure(error, self.logs)
                if failure is None or attempt == 24:
                    raise
                pause = max(min(900 * 2**attempt, 3600), server_retry_delay(failure["url"]))
                self.status("gpn", "waiting for temporary HTTP download recovery",
                            http_status=failure["http_status"], model=failure["model"],
                            chromosome=failure["chromosome"], retry_after_seconds=pause,
                            retry_at=time.time() + pause, recovery_attempt=attempt + 1)
                time.sleep(pause)


if __name__ == "__main__":
    priority.PriorityRun = HTTPRecoveryRun
    priority.main()
