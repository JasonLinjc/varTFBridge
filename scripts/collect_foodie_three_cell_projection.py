#!/usr/bin/env python3
"""Collect a descriptive, zero-aware three-cell comparison after audit passes."""
import argparse
import json
from pathlib import Path

import pandas as pd


def main(args):
    audit = json.loads((args.results / "independent_audit.json").read_text())
    assert set(audit) == {"MCH", "MCV", "RBCDW"}
    assert all(v["status"] == "passed" for v in audit.values())
    args.out.mkdir(parents=True, exist_ok=False)
    backgrounds = []
    for cell in ("K562", "GM12878", "HepG2"):
        e = pd.read_csv(args.results / "identity" / f"{cell}.harmonized_edges.tsv.gz",
                        sep="\t", dtype=str, keep_default_na=False)
        e = e[e.identity_status.eq("resolved")]
        for pid, group in e.groupby("human_program_id"):
            backgrounds.append({
                "cell": cell, "human_program_id": pid,
                "human_tf_symbols": group.human_tf_symbols.iloc[0],
                "network_footprints": group.footprint_id.nunique(),
                "network_genes": group.target_gene_id.nunique(),
                "tf_tpm_rep1": group.human_tf_tpm_rep1.iloc[0],
                "tf_tpm_rep2": group.human_tf_tpm_rep2.iloc[0],
            })
    b = pd.DataFrame(backgrounds)
    b.to_csv(args.out / "network_program_sizes.tsv", sep="\t", index=False)
    matrices, program_tables, cell_tables, shortlists = [], [], [], []
    for trait in ("MCH", "MCV", "RBCDW"):
        root = args.results / trait
        c = pd.read_csv(root / "cell_comparison.tsv", sep="\t")
        p = pd.read_csv(root / "program_comparison.tsv", sep="\t")
        cell_tables.append(c)
        program_tables.append(p)
        for (method, view), sub in p.groupby(["method", "view"]):
            # Complete all programs present in any cell; absent programs are NA,
            # present programs with no projected variant have zero counts.
            grid = pd.MultiIndex.from_product(
                [sorted(b.human_program_id.unique()), ["K562", "GM12878", "HepG2"]],
                names=["human_program_id", "cell"],
            ).to_frame(index=False)
            merged = grid.merge(b, on=["human_program_id", "cell"], how="left")
            merged["program_present"] = merged.network_footprints.notna()
            measures = ["variants", "pip_mass", "ge01", "ge05", "ge09", "loci_ge01"]
            merged = merged.merge(sub[["human_program_id", "cell"] + measures],
                                  on=["human_program_id", "cell"], how="left")
            for col in measures:
                merged.loc[merged.program_present, col] = merged.loc[
                    merged.program_present, col
                ].fillna(0)
            merged["trait"], merged["method"], merged["view"] = trait, method, view
            matrices.append(merged)
        ranked = p[(p.view == "qc_screened") & (p.ge01 > 0)].sort_values(
            ["ge09", "ge05", "ge01", "pip_mass"], ascending=False
        )
        shortlists.append(ranked.groupby(["cell", "method"]).head(10))
    pd.concat(cell_tables).to_csv(args.out / "cell_comparison.tsv", sep="\t", index=False)
    pd.concat(matrices).to_csv(args.out / "program_comparison_complete.tsv.gz",
                              sep="\t", index=False, na_rep="NA")
    pd.concat(shortlists).to_csv(args.out / "program_top10_qc.tsv", sep="\t", index=False)
    summary = {
        "complete": True, "audit_passed_traits": list(audit),
        "unique_human_programs_union": int(b.human_program_id.nunique()),
        "programs_present_all_three": int(b.groupby("human_program_id").cell.nunique().eq(3).sum()),
        "ranking": "descriptive lexicographic ge09, ge05, ge01, pip_mass; not significance",
        "absence": "zero if program exists but lacks projected evidence; NA if absent network",
    }
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    main(p.parse_args())
