#!/usr/bin/env python3
"""Validate and compare model-native PIPs and credible sets across pilot branches."""
import csv
from itertools import combinations
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

METHODS = ("rsparsepro", "susie", "finemap")
TARGETS = ("rs12928327", "rs8057409")


def model_result(branch, method, ids):
    d = branch / method
    if not (d / "executed.success").is_file():
        raise ValueError("Missing successful execution marker")
    meta = {}
    sets = {}
    if method == "rsparsepro":
        t = pd.read_csv(d / "fit.rsparsepro.txt", sep="\t").set_index("RSID")
        pip = t["PIP"]
        z = t[["Z", "z_estimated"]].apply(pd.to_numeric, errors="raise")
        if not np.isfinite(z).all().all():
            raise ValueError("Nonfinite RSparsePro Z")
        sets = {str(key): set(v.index) for key, v in t[t.cs > 0].groupby("cs")}
        log = (d / "fit.rsparsepro.log").read_text()
        outcomes = re.findall(r"algorithm (has converged|didn't converge)", log)
        if not outcomes:
            raise ValueError("Missing RSparsePro convergence log")
        meta.update(converged=outcomes[-1] == "has converged",
                    single_effect_fallback=bool(re.search(r"Iteration-->0\s", log.rsplit("vare =", 1)[-1])),
                    max_abs_z_change=float((z.Z-z.z_estimated).abs().max()))
    elif method == "susie":
        pip = pd.read_csv(d / "pip.tsv", sep="\t").set_index("rsid")["pip"]
        cs = pd.read_csv(d / "credible_sets.tsv", sep="\t")
        sets = {str(k): set(v.rsid) for k, v in cs.groupby("credible_set")}
        diag = pd.read_csv(d / "diagnostics.tsv", sep="\t").set_index("metric").value
        meta.update(converged=str(diag["converged"]).upper() == "TRUE", iterations=int(diag["iterations"]))
    else:
        pip = pd.read_csv(d / "output.snp", sep=r"\s+").set_index("rsid")["prob"]
        log = (d / "output.log_sss").read_text()
        posterior = {int(k): float(p) for k, p in re.findall(
            r"^\s+(\d+) -> ([0-9.eE+\-]+)\s*$",
            log.split("- Post-Pr(# of causal SNPs is k)   :")[-1], re.M)}
        if not posterior:
            raise ValueError("Missing FINEMAP model-size posterior")
        map_k = max(posterior, key=posterior.get)
        meta.update(converged=bool(re.search(r"configurations evaluated[^\n]*converged after", log)),
                    map_k=map_k, posterior_at_cap=posterior.get(10))
        path = d / f"output.cred{map_k}"
        if path.is_file():
            cs = pd.read_csv(path, sep=r"\s+", comment="#", dtype=str)
            sets = {key: set(cs[key].dropna()) for key in cs if re.fullmatch(r"cred\d+", key)}
        elif map_k != 0:
            meta["cs_status"] = "map_model_file_missing"

    pip = pd.to_numeric(pip, errors="raise")
    if not (pip.index.is_unique and set(pip.index) == set(ids)
            and np.isfinite(pip).all() and pip.between(0, 1).all()):
        raise ValueError("Unexpected SNP identifiers or PIPs")
    if any(not v <= set(ids) for v in sets.values()):
        raise ValueError("Credible set includes unmodeled variants")
    return pip, sets, meta


def compare(a, b, labels, comparisons, set_matches):
    p1, s1, m1 = a
    p2, s2, m2 = b
    shared = p1.index.intersection(p2.index)
    pair = pd.concat([p1.reindex(shared), p2.reindex(shared)], axis=1)
    rho = (spearmanr(pair.iloc[:, 0], pair.iloc[:, 1]).statistic
           if len(pair) > 1 and all(pair.nunique() > 1) else np.nan)
    comparisons.append(dict(**labels, shared_snps=len(shared), pip_spearman=rho,
                            lead_left=p1.idxmax(), lead_right=p2.idxmax(),
                            max_abs_pip_change=float((pair.iloc[:,0]-pair.iloc[:,1]).abs().max()),
                            converged_left=m1["converged"], converged_right=m2["converged"]))
    for first, left in s1.items():
        for second, right in s2.items():
            overlap = len(left & right)
            if overlap:
                set_matches.append(dict(**labels, set_left=first, set_right=second,
                                        size_left=len(left), size_right=len(right),
                                        overlap=overlap, jaccard=overlap/len(left | right)))


def main(root):
    with (root / "branches.tsv").open() as handle:
        branches = list(csv.DictReader(handle, delimiter="\t"))
    results, statuses, pips, cs_rows, targets = {}, [], [], [], []
    comparisons, set_matches = [], []
    for row in branches:
        name = row["branch"]
        d = root / "branches" / name
        for method in METHODS:
            keys = dict(branch=name, method=method)
            try:
                ids = (d / "ld.snplist").read_text().splitlines()
                result = model_result(d, method, ids)
            except (OSError, ValueError, KeyError, pd.errors.ParserError) as error:
                statuses.append(dict(**keys, execution="incomplete", detail=str(error)))
                continue
            pip, sets, meta = result
            results[name, method] = result
            statuses.append(dict(**keys, execution="verified", n_variants=len(ids), credible_sets=len(sets),
                                 top_snp=pip.idxmax(), top_pip=pip.max(), **meta))
            pips.append(pip.rename("pip").rename_axis("rsid").reset_index().assign(**keys))
            cs_rows.extend(dict(**keys, set_id=k, rsid=s) for k,v in sets.items() for s in sorted(v))
            if name.startswith("aorta_"):
                for snp in TARGETS:
                    targets.append(dict(**keys, rsid=snp, included=snp in pip.index, pip=pip.get(snp),
                                        credible_sets=",".join(k for k,v in sets.items() if snp in v),
                                        converged=meta["converged"]))
        for left,right in combinations(METHODS,2):
            if (name,left) in results and (name,right) in results:
                compare(results[name,left], results[name,right],
                        dict(branch_left=name, branch_right=name, method_left=left, method_right=right),
                        comparisons, set_matches)
        if name.startswith("aorta_drop"):
            for method in METHODS:
                if ("aorta_full",method) in results and (name,method) in results:
                    compare(results["aorta_full",method], results[name,method],
                            dict(branch_left="aorta_full", branch_right=name, method_left=method, method_right=method),
                            comparisons, set_matches)
    out = root / "comparison"
    out.mkdir()
    for name, rows in (("method_status",statuses), ("credible_set_members",cs_rows),
                       ("pairwise_comparison",comparisons), ("credible_set_overlap",set_matches),
                       ("aorta_target_sensitivity",targets)):
        pd.DataFrame(rows).to_csv(out/f"{name}.tsv",sep="\t",index=False)
    if pips:
        pd.concat(pips,ignore_index=True).to_csv(out/"variant_pips.tsv.gz",sep="\t",index=False)
    print(sum(x["execution"]=="verified" for x in statuses), "/", len(statuses),
          "model outputs validated; see method_status.tsv for convergence", flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
