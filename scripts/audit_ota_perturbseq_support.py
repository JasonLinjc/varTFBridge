#!/usr/bin/env python3
"""Independently check public program ranks, locus counts and frozen input hashes."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from map_ota_perturbseq_support import SOURCE, LD, identifiers, read, sha, write, dump


def main(args):
    run = args.run
    out = run / "audit"
    out.mkdir(exist_ok=False)
    mapping = run / "program_mapping"
    complete = json.loads((mapping / "COMPLETE.json").read_text())
    for name, digest in complete.items():
        if sha(mapping / name) != digest:
            raise ValueError("Changed analysis output: " + name)
    for name, digest in json.loads((mapping / "input_sha256.json").read_text()).items():
        if sha(name) != digest:
            raise ValueError("Changed frozen input: " + name)
    raw = run / "resources/raw"
    spectra = read(raw / "data/Perturbseq/cNMF/K562GW/cNMF_all.gene_spectra_score.k_60.dt_0_5.txt", index_col=0)
    members = read(mapping / "program_members_top300.tsv.gz")
    for i in range(1, 61):
        ordered = spectra.loc[i].sort_values(ascending=False, kind="stable").iloc[:300]
        rows = members.loc[members.program.eq(f"P{i}")].sort_values("rank")
        if rows.gene_id.tolist() != ordered.index.tolist():
            raise ValueError("Program ranking mismatch")
        np.testing.assert_allclose(rows.spectrum_score, ordered.values, rtol=1e-12)
    effects = read(mapping / "all_gene_program_perturbations.tsv.gz")
    np.testing.assert_allclose(effects.q_all_gene_program_tests,
                               false_discovery_control(effects.p.to_numpy()), rtol=1e-10, atol=1e-14)
    convergence = read(mapping / "cross_locus_program_convergence.tsv.gz")
    source_links = read(mapping / "trait_locus_target_links.tsv.gz", dtype=str)
    ld = read(LD, dtype=str)
    # Independent reconstruction for all MCH primary top-200 rows and both LD thresholds.
    checked = 0
    for row in convergence.loc[convergence.trait.eq("MCH") & convergence.top_n.eq(200)
                                & convergence.region_scope.eq("ordinary_primary")].itertuples(index=False):
        d = source_links.loc[source_links.trait.eq("MCH") & source_links.cell.eq(row.cell)
                              & source_links.region_scope.eq("ordinary_primary")]
        if row.panel == "P1":
            d = d.loc[d.tier.eq("P1")]
        genes = set(members.loc[members.program.eq(row.program) & members["rank"].le(200), "gene_id"])
        d = d.loc[d.target_gene_id.isin(genes)]
        threshold = row.unit_definition.rsplit("_", 1)[-1]
        d = d.merge(ld.loc[ld.threshold.eq(threshold), ["locus_id", "unit_id"]], on="locus_id", validate="many_to_one")
        assert d.unit_id.nunique() == row.hit_units
        assert d.variant_key.nunique() == row.hit_variants
        assert d.target_gene_id.nunique() == row.hit_genes
        r = d.loc[d.unit_id.ne(row.dominant_unit)]
        assert r.unit_id.nunique() == row.remaining_units_after_drop1
        checked += 1
    chains = read(SOURCE / "chains/all_candidate_chains.tsv.gz", dtype=str)
    nodes = read(mapping / "candidate_node_coverage.tsv.gz", dtype=str)
    components = read(mapping / "tf_component_identifiers.tsv.gz", dtype=str)
    coverage = []
    for cell in ("K562", "GM12878", "HepG2"):
        for scope in ("P1", "P1_P2", "all_chains"):
            d = chains.loc[chains.cell.eq(cell)]
            if scope != "all_chains":
                pattern = "P1" if scope == "P1" else ("P1", "P2")
                d = d.loc[d.primary_ordinary_priority.str.startswith(pattern)]
            for role in ("target", "TF_component"):
                ids = set(d.target_gene_id) if role == "target" else set(components.loc[
                    components.cell.eq(cell) & components.human_program_id.isin(d.human_program_id), "gene_id"])
                n = nodes.loc[nodes.cell.eq(cell) & nodes.role.eq(role) & nodes.gene_id.isin(ids)].drop_duplicates("gene_id")
                coverage.append(dict(cell=cell, scope=scope, role=role, variants=d.variant_key.nunique(),
                    nodes=len(n), source_id_mapped=int(n.source_symbol.ne("").sum()),
                    loadings_measured=int(n.program_loadings_measured.eq("True").sum()),
                    perturbation_measured=int(n.gene_knockdown_measured.eq("True").sum()),
                    any_significant_program_perturbation=int(pd.to_numeric(n.significant_perturbed_programs_n, errors="coerce").gt(0).sum())))
    write(pd.DataFrame(coverage), out / "scoped_coverage.tsv")
    # Focused examples retain all competing TFs and targets, not just supporting rows.
    links = read(mapping / "chain_program_evidence.tsv.gz", dtype=str)
    focus = links.loc[links.cell.eq("K562") & links.rsid.isin(["rs144204502", "rs4332427", "rs79548834", "rs73900579"])]
    fields = ["rsid", "human_tf_symbols", "target_gene_symbol", "primary_ordinary_priority", "program", "program_label",
              "target_program_rank", "target_knockdown_beta", "target_knockdown_q", "tf_component_perturbation_details"]
    write(focus[fields].drop_duplicates(), out / "focus_candidate_program_support.tsv")
    selected = convergence.loc[convergence.cell.eq("K562") & convergence.trait.eq("MCH")
        & convergence.region_scope.eq("ordinary_primary") & convergence.top_n.eq(200)
        & convergence.unit_definition.str.endswith("0.1")]
    write(selected.sort_values(["panel", "hit_units"], ascending=[True, False]), out / "MCH_primary_program_summary.tsv")
    # Keep raw source matrix covered genes without top-300 membership distinct from unmeasured genes.
    all_top300 = set(members.gene_id)
    scope_universe = dict(loading_genes=len(spectra.columns), ever_top300_genes=len(all_top300),
                         measured_genes_not_top300=len(set(spectra.columns) - all_top300))
    findings = dict(status="passed", raw_programs_independently_checked=60,
        q_values_independently_checked=len(effects), MCH_locus_summaries_independently_checked=checked,
        frozen_input_sha256_verified=True, previous_results_modified=False,
        resource_id="17174974", resource_version="v3", scoped_coverage=coverage,
        program_universe=scope_universe, inference="descriptive_convergence_only; no calibrated genetic enrichment claim",
        non_MCH_LD_status="clumped_regions_only; cross-locus residual LD not certified")
    dump(out / "audit_summary.json", findings)
    dump(out / "COMPLETE.json", {p.name: sha(p) for p in out.iterdir() if p.is_file()})
    print(json.dumps(findings, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True, type=Path)
    main(parser.parse_args())
