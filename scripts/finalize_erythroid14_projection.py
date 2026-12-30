#!/usr/bin/env python3
"""Preservation, old-pilot regression checks and fourteen-trait summaries."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from project_foodie_three_cell_finemapping import ERYTHROID_TRAITS


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(2**20), b""):
            result.update(block)
    return result.hexdigest()


def read(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False, dtype=str)


def preserve(args):
    files = [args.old / r for r in (
        "summary/summary.json", "chains/all_candidate_chains.tsv.gz",
        "evidence/all_projection_eligibility.tsv.gz",
        "evidence/all_resolved_motif_allele_scores.tsv.gz",
        "scaffold/K562.reference_network.tsv.gz", "scaffold/GM12878.reference_network.tsv.gz",
        "scaffold/HepG2.reference_network.tsv.gz",
    )]
    (args.run / "preserved_results.json").write_text(json.dumps(
        {str(p): digest(p) for p in files}, indent=2
    ) + "\n")


def finalize(args):
    preserved = json.loads((args.run / "preserved_results.json").read_text())
    assert all(digest(Path(p)) == expected for p, expected in preserved.items())
    audits, comparisons = {}, []
    for trait in ERYTHROID_TRAITS:
        root = args.run / "projection" / trait
        audit = json.loads((root / "independent_audit.json").read_text())
        assert audit[trait]["status"] == "passed"
        audits[trait] = audit[trait]
        comparisons.append(read(root / "cell_comparison.tsv"))
    pd.concat(comparisons).to_csv(args.run / "results/summary/trait_cell_method_projection.tsv", sep="\t", index=False)
    oldprojection = args.old.parents[1] / "foodie_three_cell_projection_20261021/results_v2"
    regression = {}
    for trait in ("MCH", "MCV", "RBCDW"):
        for filename in ("variant_network_projection.tsv.gz", "cell_comparison.tsv"):
            old = read(oldprojection / trait / filename)
            new = read(args.run / "projection" / trait / filename)
            keys = ["cell", "variant_key"] if "variant_key" in old else ["cell", "method", "view"]
            pd.testing.assert_frame_equal(old.sort_values(keys).reset_index(drop=True),
                                          new.sort_values(keys).reset_index(drop=True))
        regression[trait] = "full_projection_and_cell_counts_identical"
    root = args.run / "results"
    chains = read(root / "chains/all_candidate_chains.tsv.gz")
    oldchains = read(args.old / "chains/all_candidate_chains.tsv.gz")
    assert set(oldchains.chain_id) <= set(chains.chain_id)
    scores = pd.read_csv(root / "evidence/all_resolved_motif_allele_scores.tsv.gz", sep="\t")
    oldscores = pd.read_csv(args.old / "evidence/all_resolved_motif_allele_scores.tsv.gz", sep="\t")
    keys = ["variant_key", "motif_id"]
    shared = oldscores.merge(scores, on=keys, suffixes=("_old", "_new"), validate="one_to_one")
    assert len(shared) == len(oldscores)
    for col in set(oldscores) - set(keys):
        np.testing.assert_allclose(shared[col + "_old"], shared[col + "_new"], atol=1e-12, rtol=0)
    eligibility = read(root / "evidence/all_projection_eligibility.tsv.gz")
    ordinary = eligibility.oversized.eq("False")
    for method, raw, qc in (
        ("finemap", "finemap_pip", "finemap_qc_screen"),
        ("gctb", "gctb_PIP", "gctb_qc_screen"),
    ):
        expected = pd.to_numeric(eligibility[raw], errors="coerce").where(ordinary & eligibility[qc].eq("True"))
        actual = pd.to_numeric(eligibility["ordinary_" + method + "_eligible_pip"], errors="coerce")
        np.testing.assert_allclose(expected, actual, equal_nan=True)
    selected = read(root / "evidence/selected_trait_variant_cell.tsv.gz")
    ordinary_keys = set(zip(selected.loc[selected.selected_primary_ordinary.eq("True"), "cell"],
                            selected.loc[selected.selected_primary_ordinary.eq("True"), "variant_key"]))
    has_ordinary = pd.Series([(c, k) in ordinary_keys for c, k in zip(chains.cell, chains.variant_key)], index=chains.index)
    assert (has_ordinary == chains.has_ordinary_genetic_support.eq("True")).all()
    assert (chains.primary_ordinary_priority.eq("not_in_primary_ordinary") == ~has_ordinary).all()
    ordinary_strong = {}
    for key, group in selected.groupby(["cell", "variant_key"]):
        f = pd.to_numeric(group.ordinary_finemap_eligible_pip, errors="coerce")
        g = pd.to_numeric(group.ordinary_gctb_eligible_pip, errors="coerce")
        ordinary_strong[key] = bool((f.ge(.9) | g.ge(.9) | (f.ge(.5) & g.ge(.5))).any())
    expected_strong = pd.Series([ordinary_strong[x] for x in zip(chains.cell, chains.variant_key)], index=chains.index)
    assert (expected_strong == chains.primary_ordinary_strong_genetic_support.eq("True")).all()
    motif_expr = chains.motif_screen_pass.eq("True") & chains.expressed_both_reps.eq("True")
    assert (chains.primary_ordinary_priority.str.startswith("P1") == (has_ordinary & expected_strong & motif_expr)).all()
    counts = []
    for (trait, cell), group in selected.groupby(["trait", "cell"]):
        for scope, sub in (("all_qc", group), ("primary_ordinary", group.loc[group.oversized.eq("False")]),
                           ("oversized_sensitivity", group.loc[group.oversized.eq("True")])):
            counts.append(dict(trait=trait, cell=cell, scope=scope, selected_variants=sub.variant_key.nunique(),
                               regional_loci=sub.locus_id.nunique()))
    pd.DataFrame(counts).to_csv(root / "summary/selected_by_trait_cell_scope.tsv", sep="\t", index=False)
    priority = []
    for scope, column, frame in (
        ("all_qc", "priority", chains),
        ("primary_ordinary", "primary_ordinary_priority", chains.loc[has_ordinary]),
        ("oversized_only_sensitivity", "priority", chains.loc[~has_ordinary]),
    ):
        for (cell, tier), group in frame.groupby(["cell", column]):
            priority.append(dict(scope=scope, cell=cell, priority=tier, chains=len(group),
                                 variants=group.variant_key.nunique(), genes=group.target_gene_id.nunique()))
    pd.DataFrame(priority).to_csv(root / "summary/priority_by_scope.tsv", sep="\t", index=False)
    result = dict(
        status="passed", audited_traits=list(audits), old_results_hashes_unchanged=len(preserved),
        old_pilot_projection_regression=regression, old_chain_ids_preserved=len(oldchains),
        old_motif_score_rows_reproduced=len(shared),
        ordinary_supported_chain_variants=chains.loc[has_ordinary].variant_key.nunique(),
        oversized_only_chain_variants=chains.loc[~has_ordinary].variant_key.nunique(),
        note="Ordinary/all priorities differ legitimately. Counts are descriptive, not causal/FDR certification.",
    )
    (root / "summary/final_audit.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["preserve", "finalize"])
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--old", type=Path, required=True)
    arguments = parser.parse_args()
    {"preserve": preserve, "finalize": finalize}[arguments.mode](arguments)
