#!/usr/bin/env python3
"""One-shot workflow handoff: submit gene-pair computation after verified downloads.

This is an internal dependency waiter, not a recurring monitoring automation.
It stops on completion, download failure, or a bounded deadline.
"""

import argparse
import json
import os
from pathlib import Path
import subprocess
import time


def main(args):
    receipt = args.run / "gene_stage_handoff.json"
    if receipt.exists():
        raise FileExistsError("A handoff receipt already exists; inspect before retrying")
    start = time.monotonic()
    while time.monotonic() - start < args.deadline_seconds:
        ready = (args.run / "resources/gene_level_members_extraction.json").is_file()
        mapped = (args.run / "program_mapping/COMPLETE.json").is_file()
        if ready and mapped:
            command = ["sbatch", "--parsable", "--partition=cpu2", "--cpus-per-task=2",
                       "--mem=12G", "--time=01:00:00", "--job-name=ota_gene_pairs",
                       "--output=" + str(args.run / "logs/gene_pairs_%j.log"), str(args.script)]
            result = subprocess.run(command, check=True, capture_output=True, text=True)
            job = result.stdout.strip().split(";")[0]
            if not job.isdigit():
                raise ValueError("Unexpected Slurm submission response")
            receipt.write_text(json.dumps(dict(status="submitted", job_id=job, command=command,
                                               prior_results_modified=False), indent=2) + "\n")
            print("Submitted gene-pair stage " + job, flush=True)
            return
        try:
            os.kill(args.download_pid, 0)
        except ProcessLookupError:
            # Allow the final receipt write to become visible on the shared filesystem.
            time.sleep(3)
            if not (args.run / "resources/gene_level_members_extraction.json").exists():
                receipt.write_text(json.dumps(dict(status="download_failed_no_submission",
                    download_pid=args.download_pid, prior_results_modified=False), indent=2) + "\n")
                raise RuntimeError("Download ended without validated extraction receipt")
        time.sleep(15)
    receipt.write_text(json.dumps(dict(status="deadline_exceeded_no_submission",
        download_pid=args.download_pid, prior_results_modified=False), indent=2) + "\n")
    raise TimeoutError("Public resource handoff deadline reached")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--script", type=Path, required=True)
    parser.add_argument("--download-pid", type=int, required=True)
    parser.add_argument("--deadline-seconds", type=int, default=10800)
    main(parser.parse_args())
