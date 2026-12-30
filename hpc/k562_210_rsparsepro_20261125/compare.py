"""Identify local signals by membership, retaining ambiguous matches and tied leads."""
from pathlib import Path

import pandas as pd


def baselines(src, target, status):
    rows = []
    fm = pd.read_csv(src/"finemap/output.snp", sep=r"\s+").set_index("rsid")
    row = dict(method="FINEMAP", score=float(fm.at[target,"prob"]), groups=[])
    files = []
    for path in (src/"finemap").glob("output.cred[0-9]*"):
        with path.open() as handle:
            probability = float(handle.readline().split("=")[-1])
        files.append((probability, path))
    if files:
        posterior, path = max(files)
        tab = pd.read_csv(path, sep=r"\s+", comment="#")
        row.update(setting=path.name, k_probability=posterior)
        for col in [c for c in tab if c.startswith("cred")]:
            vals = tab[[col, col.replace("cred","prob")]].dropna()
            if target in set(vals[col]):
                row["groups"].append(dict(ids=vals[col].tolist(), leads=vals.loc[vals.iloc[:,1]==vals.iloc[:,1].max(),col].tolist()))
    rows.append(row)
    row = dict(method="SuSiE", score=None, groups=[], status=status)
    if (src/"susie/pip.tsv").is_file():
        pips = pd.read_csv(src/"susie/pip.tsv", sep="\t").set_index("rsid").pip
        row["score"] = float(pips.at[target])
    if status == "converged" and (src/"susie/credible_sets.tsv").is_file():
        sets = pd.read_csv(src/"susie/credible_sets.tsv", sep="\t")
        for _, vals in sets.groupby("credible_set"):
            if target in set(vals.rsid):
                # Marginal PIP ranks a member here; this is not a SuSiE alpha weight.
                row["groups"].append(dict(ids=vals.rsid.tolist(), leads=vals.loc[vals.pip==vals.pip.max(),"rsid"].tolist()))
    rows.append(row)
    return rows


def evaluate(x, scores, sets, history, refs, pos):
    key, target = x.variant_key, x.rsid
    in_fp = set(pos.index[pos.between(int(x.fp_start0)+1, int(x.fp_end0))])
    assert target in in_fp
    groups = {g: v for g,v in sets.groupby("group")}
    hit = [g for g,v in groups.items() if target in set(v.rsid)]
    assert len(hit) <= 1
    baseline_groups = [group for ref in refs for group in ref["groups"]]
    # If the target drops out, require a unique overlapping group across all
    # original target sets. An ambiguous group cannot locate a shifted lead.
    overlaps = [g for g,v in groups.items() if any(set(v.rsid).intersection(old["ids"]) for old in baseline_groups)]
    selected = hit or overlaps
    row = dict(variant_key=key, rsid=target, trait=x.trait, locus_id=x.locus_id,
               fp_id=x.fp_id, score=float(scores.at[target]), member=bool(hit),
               match="by_target" if hit else "by_members" if len(overlaps)==1 else "ambiguous" if overlaps else "unmatched",
               converged=history[-1]["converged"], K=history[-1]["K"], vare=history[-1]["vare"])
    triggers = []
    if not hit and baseline_groups:
        triggers.append("lost_target_membership")
    if history[-1]["K"] == 1 and (baseline_groups or hit):
        triggers.append("single_effect_fallback_with_candidate_signal")
    if not row["converged"]:
        triggers.append("adaptive_nonconvergence")
    if len(selected)==1:
        v = groups[selected[0]]
        lead = v[v.weight == v.weight.max()].rsid.tolist()
        row.update(cs_size=len(v), leads=";".join(lead), lead_in_fp=all(i in in_fp for i in lead),
                   lead_any_in_fp=any(i in in_fp for i in lead),
                   target_local_rank=(1 + int((v.weight > v.loc[v.rsid == target, "weight"].iloc[0]).sum()) if hit else None),
                   target_is_lead=target in lead, fp_cs_weight=float(v.loc[v.rsid.isin(in_fp),"weight"].sum()))
        if any(all(i in in_fp for i in g["leads"]) for g in baseline_groups) and any(i not in in_fp for i in lead):
            triggers.append("lead_outside_or_tied_outside")
    for ref in refs:
        name = ref["method"]
        row[name+"_pip"] = ref["score"]
        row[name+"_target_cs_sizes"] = ";".join(str(len(v["ids"])) for v in ref["groups"])
        row[name+"_local_leads"] = ";".join(i for g in ref["groups"] for i in g["leads"])
    row["fixed_trigger"] = ";".join(triggers)
    return row
