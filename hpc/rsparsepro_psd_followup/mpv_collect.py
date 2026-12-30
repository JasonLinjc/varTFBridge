#!/usr/bin/env python3
"""Compare the frozen MPV baseline with the prespecified rs1172133 exclusion."""
import csv
from pathlib import Path
import sys

import pandas as pd
from collect import METHODS, compare, model_result


def main(root):
    out = root / "comparison"
    out.mkdir()
    comparisons, overlaps, targets, statuses = [], [], [], []
    for method in METHODS:
        results = []
        for name in ("mpv_full", "mpv_drop_rs1172133"):
            branch = root / "branches" / name
            try:
                ids = (branch / "ld.snplist").read_text().splitlines()
                p, c, m = model_result(branch, method, ids)
            except (ValueError, OSError, KeyError) as exc:
                statuses.append(dict(branch=name, method=method, status="incomplete", detail=str(exc)))
                continue
            statuses.append(dict(branch=name, method=method, status="collected", n_cs=len(c), **m))
            results.append((p, c, m))
            for snp in ("rs1172133", "rs1668871", "rs1768584", "rs9326600"):
                groups = [s for s in c.values() if snp in s]
                targets.append(dict(branch=name, method=method, rsid=snp, included=snp in p.index,
                                    pip=p.get(snp), credible_set_sizes=",".join(map(str, map(len, groups)))))
        if len(results) == 2:
            compare(*results, dict(method=method), comparisons, overlaps)
    for name, rows in (("status", statuses), ("targets", targets),
                       ("branch_comparison", comparisons), ("credible_set_overlap", overlaps)):
        pd.DataFrame(rows).to_csv(out/f"{name}.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
