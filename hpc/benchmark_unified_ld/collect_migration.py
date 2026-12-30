#!/usr/bin/env python3
"""Audit output presence and compare each method against its original LD run."""
import csv
from pathlib import Path
import sys

import pandas as pd
from scipy.stats import spearmanr
from collect import model_result


def main(root):
    records = []
    with (root / "loci.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for row in rows:
        old = Path(row["original"])
        new = root / "loci" / row["panel"] / row["locus_id"]
        ids = (old / "ld.snplist").read_text().splitlines()
        for method in ("susie", "finemap"):
            out = {key: row[key] for key in ("index", "panel", "trait", "locus_id", "n_snps")}
            out.update(method=method, ld_reused=bool(row["ld_to_use"]),
                       fit_reused=method=="finemap" and bool(row["finemap_reuse"]))
            try:
                if not (new / "prepared.success").is_file():
                    raise ValueError("LD preparation missing")
                if (new/"ld.snplist").read_text().splitlines()!=ids:
                    raise ValueError("New SNP order differs")
                p1, s1, m1 = model_result(old, method, ids, check_marker=False)
                p2, s2, m2 = model_result(new, method, ids)
                a, b = p1.reindex(ids), p2.reindex(ids)
                a_top, b_top = a.idxmax(), b.idxmax()
                a_sets = [s for s in s1.values() if a_top in s]
                b_sets = [s for s in s2.values() if a_top in s]
                out.update(execution="verified", old_converged=m1["converged"],
                           new_converged=m2["converged"], old_cs_count=len(s1), new_cs_count=len(s2),
                           old_top=a_top, new_top=b_top, old_top_pip=a.loc[a_top],
                           old_top_pip_new=b.loc[a_top], new_top_pip=b.loc[b_top],
                           pip_spearman=(spearmanr(a,b).statistic if a.nunique()>1 and b.nunique()>1 else None),
                           max_abs_pip_change=(a-b).abs().max(),
                           old_top_cs_best_jaccard=max((len(x&y)/len(x|y) for x in a_sets
                                                       for y in b_sets),default=None),
                           old_cap_mass=m1.get("posterior_at_cap"), new_cap_mass=m2.get("posterior_at_cap"),
                           old_cs_status=m1.get("cs_status"), new_cs_status=m2.get("cs_status"))
            except (OSError, ValueError, KeyError) as e:
                out.update(execution="incomplete", detail=str(e))
            records.append(out)
    path = root / "comparison"
    path.mkdir()
    frame = pd.DataFrame(records)
    frame.to_csv(path/"locus_ld_comparison.tsv",sep="\t",index=False)
    frame.groupby(["panel","method","execution"]).size().rename("loci").to_csv(
        path/"completion.tsv",sep="\t")
    print(frame.groupby(["panel","method","execution"]).size().to_string(),flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
