#!/usr/bin/env python3
"""Compare signed LD and summary-statistic conditional Z for disputed MPV SNPs."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from collect import model_result


def main(root, pilot, qc):
    mpv = pilot / "branches/mpv_full"
    ids = (mpv / "ld.snplist").read_text().splitlines()
    by_id = {s: i for i, s in enumerate(ids)}
    pips, sets = {}, {}
    for method in ("rsparsepro", "susie", "finemap"):
        pips[method], sets[method], _ = model_result(mpv, method, ids)
    shared = next(cs for cs in sets["rsparsepro"].values() if "rs1768584" in cs)
    assert shared in sets["finemap"].values() and len(shared) == 2
    targets = sorted(shared | {"rs1172133", "rs9326600"})
    positions = {by_id[s]: s for s in targets}
    with (mpv / "summary.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert [r["rsid"] for r in rows] == ids
    z = np.array([float(r["z"]) for r in rows])
    with qc.open() as f:
        residual = {r["rsid"]: r for r in csv.DictReader(f, delimiter="\t") if r["rsid"] in targets}
    ld = {}
    with (mpv / "ld.ld").open("rb") as f:
        for index, line in enumerate(f):
            if index in positions:
                vector = np.fromstring(line, dtype=float, sep=" ")
                assert len(vector) == len(ids)
                ld[positions[index]] = vector
            if len(ld) == len(targets):
                break
    assert len(ld) == len(targets)
    records = []
    for target in targets:
        i = by_id[target]
        for other in targets:
            j = by_id[other]
            if i == j:
                continue
            r = ld[target][j]
            assert abs(r-ld[other][i]) < 1e-10
            var = 1-r*r
            cond_z = (z[i]-r*z[j])/np.sqrt(var) if var > 1e-8 else None
            records.append(dict(
                target=target, conditioned_on=other, r=r, r2=r*r,
                target_marginal_z=z[i], conditional_z_approx=cond_z,
                af_delta=residual[target]["abs_af_delta"],
                rss_standardized_residual=residual[target]["standardized_residual"],
                **{f"{m}_pip":pips[m].loc[target] for m in pips},
            ))
    with (root / "mpv_pairwise_audit.tsv").open("x") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    with (root / "mpv_audit.json").open("x") as f:
        json.dump({"shared_set":sorted(shared), "targets":targets,
                   "conditional_z_note":"Pairwise approximation on signed external LD, not individual-level conditional regression."},
                  f, indent=2)
    print(targets, flush=True)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
