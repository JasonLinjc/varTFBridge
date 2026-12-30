"""Take a read-only scientific and scheduler status snapshot."""
import collections
import csv
import json
import subprocess
from datetime import datetime
from pathlib import Path

root = Path.cwd()
job = (root/"jobs.tsv").read_text().splitlines()[0].split()[1]
states = subprocess.check_output(["squeue", "-r", "-j", job, "-h", "-o", "%T"], text=True)
accounting = subprocess.check_output(["sacct", "-nXP", "-j", job, "-o", "State,ExitCode"],text=True)
r = list(csv.DictReader((root/"regions.tsv").open(),delimiter="\t"))
receipt = dict(observed=datetime.now().astimezone().isoformat(), remote=str(root), job=job,
               regions=len(r), queue_counts=dict(collections.Counter(states.split())),
               accounting_raw_counts=dict(collections.Counter(accounting.splitlines())))
records = []
complete = []
for region in r:
    folder = root/"results"/region["locus"]
    if (folder/"complete.json").exists():
        complete.append(json.loads((folder/"complete.json").read_text()))
    path = folder/"adaptive_target.tsv"
    if path.exists():
        with path.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        if rows:
            records.extend(rows)
receipt.update(regions_all_requested_branches_complete=len(complete),
               adaptive_regions_with_candidate_rows=len(set(x["locus_id"] for x in records)),
               adaptive_candidate_rows=len(records),
               completed_reuse_regions=sum(bool(x["reuse"]) for x in complete),
               fixed_pairs_in_completed_regions=sum(x["fixed"] for x in complete))
print(json.dumps(receipt, indent=2))
