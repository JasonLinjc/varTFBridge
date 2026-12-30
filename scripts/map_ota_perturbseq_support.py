#!/usr/bin/env python3
"""Add external K562 perturbation evidence without changing frozen FOODIE results.

Program convergence is descriptive and locus-aware, not a calibrated GWAS
enrichment test. Gene knockdown effects do not validate variant-specific edges.
"""

import argparse
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd


BASE = Path("/__vartfbridge__/work/varTFBridge")
SOURCE = BASE / "foodie_erythroid14_projection_20261022/results"
SCAFFOLD = BASE / "foodie_eregulon_calibration_20261021/base"
LD = BASE / "foodie_mch_allqc_ld_calibration_20261025/prepared/unit_membership.tsv"
CELLS = ("K562", "GM12878", "HepG2")


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", keep_default_na=False, **kwargs)


def write(frame, path):
    frame.to_csv(path, sep="\t", index=False, na_rep="")


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n")


def bh(values):
    a = np.asarray(values, dtype=float)
    result = np.full(len(a), np.nan)
    valid = np.isfinite(a)
    x = a[valid]
    if ((x < 0) | (x > 1)).any():
        raise ValueError("Invalid source P value")
    order = np.argsort(x, kind="stable")
    q = np.minimum.accumulate((x[order] * len(x) / np.arange(1, len(x) + 1))[::-1])[::-1]
    out = np.empty(len(x))
    out[order] = np.minimum(q, 1)
    result[valid] = out
    return result


def identifiers(raw):
    frame = read(raw / "data/gencode_v41_gname_gid_ALL_sorted_onlyID", header=None,
                 names=["gene_id", "source_symbol"], dtype=str).drop_duplicates()
    frame["gene_id"] = frame.gene_id.str.replace(r"\.\d+$", "", regex=True)
    unique_id = frame.groupby("gene_id").source_symbol.nunique().eq(1)
    unique_symbol = frame.groupby("source_symbol").gene_id.nunique().eq(1)
    clean = frame.loc[frame.gene_id.isin(unique_id[unique_id].index)
                      & frame.source_symbol.isin(unique_symbol[unique_symbol].index)]
    return frame, clean.set_index("gene_id").source_symbol.to_dict(), clean.set_index("source_symbol").gene_id.to_dict()


def verify_extraction(run, stem):
    receipt = run / "resources" / (stem + "_extraction.json")
    for row in json.loads(receipt.read_text()):
        if sha(row["path"]) != row["sha256"]:
            raise ValueError("Changed public resource: " + row["member"])
    return receipt


def components(chains, by_id, by_symbol):
    parts = []
    for cell in CELLS:
        net = read(SOURCE / "scaffold" / f"{cell}.reference_network.tsv.gz", dtype=str,
                   usecols=["human_program_id", "human_tf_symbols", "human_ensembl_ids"]).drop_duplicates()
        for row in net.itertuples(index=False):
            symbols = re.split(r"::|;", row.human_tf_symbols)
            ids = row.human_ensembl_ids.split(";")
            if len(symbols) != len(ids):
                raise ValueError("TF component/identifier mismatch")
            for symbol, gene_id in zip(symbols, ids):
                parts.append(dict(cell=cell, human_program_id=row.human_program_id,
                                  tf_component=symbol, gene_id=gene_id.split(".")[0]))
    comp = pd.DataFrame(parts).drop_duplicates()
    required = chains[["cell", "human_program_id", "human_tf_symbols"]].drop_duplicates()
    missing = required.merge(comp[["cell", "human_program_id"]].drop_duplicates(), how="left",
                             on=["cell", "human_program_id"], indicator=True)
    for row in missing.loc[missing._merge.eq("left_only")].itertuples(index=False):
        for symbol in re.split(r"::|;", row.human_tf_symbols):
            parts.append(dict(cell=row.cell, human_program_id=row.human_program_id,
                              tf_component=symbol, gene_id=by_symbol.get(symbol, "")))
    comp = pd.DataFrame(parts).drop_duplicates()
    comp = comp.merge(required[["cell", "human_program_id"]], on=["cell", "human_program_id"], validate="many_to_one")
    comp["source_symbol"] = comp.gene_id.map(by_id).fillna("")
    comp["identifier_status"] = np.where(comp.source_symbol.ne(""), "stable_id_mapped", "unmapped_or_ambiguous")
    return comp


def map_programs(args):
    run, raw = args.run, args.run / "resources/raw"
    verify_extraction(run, "bootstrap_members")
    out = run / "program_mapping"
    out.mkdir(exist_ok=False)
    paths = [SOURCE / "chains/all_candidate_chains.tsv.gz", SOURCE / "evidence/all_projection_eligibility.tsv.gz", LD]
    paths += [SCAFFOLD / f"{c}.base_edges.tsv.gz" for c in CELLS]
    paths += [SOURCE / "scaffold" / f"{c}.reference_network.tsv.gz" for c in CELLS]
    paths += [run / "resources/Supplementary_Table_3.xlsx", run / "resources/Supplementary_Table_4.xlsx"]
    source_hashes = {str(p): sha(p) for p in paths}
    chains = read(paths[0], dtype=str)
    if not chains.chain_id.is_unique:
        raise ValueError("Duplicate frozen chain IDs")
    mapping, by_id, by_symbol = identifiers(raw)
    comp = components(chains, by_id, by_symbol)
    write(comp, out / "tf_component_identifiers.tsv.gz")
    labels = pd.read_excel(run / "resources/Supplementary_Table_3.xlsx", sheet_name="Programs_annotation")
    labels = labels.rename(columns={"Program": "program", "Curated_annotation": "program_label"})
    labels["program_label"] = labels.program_label.str.strip()
    if set(labels.program) != {f"P{i}" for i in range(1, 61)} or not labels.program.is_unique:
        raise ValueError("Incomplete publisher program annotations")
    write(labels, out / "program_annotations.tsv")
    spectra = read(raw / "data/Perturbseq/cNMF/K562GW/cNMF_all.gene_spectra_score.k_60.dt_0_5.txt", index_col=0)
    if list(spectra.index) != list(range(1, 61)) or not spectra.columns.is_unique:
        raise ValueError("Unexpected program/gene matrix orientation")
    spectra.index = [f"P{i}" for i in spectra.index]
    spectra.columns = spectra.columns.str.replace(r"\.\d+$", "", regex=True)
    members = []
    for program, scores in spectra.iterrows():
        top = scores.sort_values(ascending=False, kind="stable").iloc[:300]
        members.extend(dict(program=program, gene_id=gid, spectrum_score=score, rank=rank)
                       for rank, (gid, score) in enumerate(top.items(), 1))
    members = pd.DataFrame(members)
    members["source_symbol"] = members.gene_id.map(by_id).fillna("")
    members = members.merge(labels[["program", "program_label"]], on="program", validate="many_to_one")
    write(members, out / "program_members_top300.tsv.gz")
    effects = []
    for i in range(1, 61):
        frame = read(raw / f"data/Perturbseq/cNMF_regulation/K562GW/K60_program{i}_perturb_effects.txt")
        if not frame.GENE.is_unique:
            raise ValueError("Repeated perturbed gene")
        frame = frame.rename(columns={"GENE": "source_symbol", "lm_es": "knockdown_beta", "lm_p": "p"})
        frame["program"] = f"P{i}"
        effects.append(frame)
    effects = pd.concat(effects, ignore_index=True)
    effects["gene_id"] = effects.source_symbol.map(by_symbol).fillna("")
    effects["q_all_gene_program_tests"] = bh(effects.p)
    effects["q_within_program"] = effects.groupby("program").p.transform(bh)
    effects["knockdown_direction"] = np.where(effects.knockdown_beta.lt(0), "decreases_program", "increases_program")
    effects["source_p_underflow_zero"] = effects.p.eq(0)
    write(effects, out / "all_gene_program_perturbations.tsv.gz")
    covered_ids = set(spectra.columns)
    perturb_ids = set(effects.loc[effects.gene_id.ne(""), "gene_id"])
    sig = effects.loc[effects.q_all_gene_program_tests.le(.05) & effects.gene_id.ne("")]
    sig_counts = sig.groupby("gene_id").program.nunique()
    member_counts = members.loc[members["rank"].le(200)].groupby("gene_id").program.nunique()
    targets = chains[["cell", "target_gene_id", "target_gene_symbol"]].drop_duplicates().rename(
        columns={"target_gene_id": "gene_id", "target_gene_symbol": "input_symbol"})
    targets["role"] = "target"
    nodes = comp[["cell", "gene_id", "tf_component"]].drop_duplicates().rename(columns={"tf_component": "input_symbol"})
    nodes["role"] = "TF_component"
    nodes = pd.concat([targets, nodes], ignore_index=True).drop_duplicates()
    nodes["source_symbol"] = nodes.gene_id.map(by_id).fillna("")
    nodes["program_loadings_measured"] = nodes.gene_id.isin(covered_ids)
    nodes["gene_knockdown_measured"] = nodes.gene_id.isin(perturb_ids)
    nodes["top200_programs_n"] = nodes.gene_id.map(member_counts).fillna(0).astype(int)
    nodes.loc[~nodes.program_loadings_measured, "top200_programs_n"] = np.nan
    nodes["significant_perturbed_programs_n"] = nodes.gene_id.map(sig_counts).fillna(0).astype(int)
    nodes.loc[~nodes.gene_knockdown_measured, "significant_perturbed_programs_n"] = np.nan
    nodes["cell_evidence_scope"] = np.where(nodes.cell.eq("K562"), "same_cell_K562", "cross_context_K562_not_cell_validation")
    write(nodes, out / "candidate_node_coverage.tsv.gz")
    queried = effects.loc[effects.gene_id.isin(nodes.gene_id)].merge(labels[["program", "program_label"]], on="program")
    write(queried, out / "candidate_gene_program_perturbations.tsv.gz")
    backgrounds = []
    for cell in CELLS:
        net = read(SCAFFOLD / f"{cell}.base_edges.tsv.gz", dtype=str)
        net["cre"] = net.chrom + ":" + net.element_start + "-" + net.element_end
        bg = net.groupby("target_gene_id").agg(network_cre_degree=("cre", "nunique"),
             network_tf_degree=("human_program_id", "nunique"), target_symbol=("target_gene_symbol", "first"),
             tpm_rep1=("target_tpm_rep1", "first"), tpm_rep2=("target_tpm_rep2", "first")).reset_index()
        bg = bg.rename(columns={"target_gene_id": "gene_id"})
        bg["cell"] = cell
        bg["program_loadings_measured"] = bg.gene_id.isin(covered_ids)
        bg["gene_knockdown_measured"] = bg.gene_id.isin(perturb_ids)
        backgrounds.append(bg)
    background = pd.concat(backgrounds, ignore_index=True)
    write(background, out / "observable_target_background.tsv.gz")
    node_stats = nodes.groupby(["cell", "role"]).agg(nodes=("gene_id", "size"),
        stable_id_mapped=("source_symbol", lambda x: x.ne("").sum()),
        program_loadings_measured=("program_loadings_measured", "sum"),
        gene_knockdown_measured=("gene_knockdown_measured", "sum"),
        significant_program_perturbation=("significant_perturbed_programs_n", lambda x: x.gt(0).sum())).reset_index()
    write(node_stats, out / "coverage_summary.tsv")
    # Only observed top-300 membership links: absence is not program exclusion.
    links = chains.merge(members.rename(columns={"gene_id": "target_gene_id", "rank": "target_program_rank",
                                                 "source_symbol": "target_source_symbol"}), on="target_gene_id")
    te = effects.loc[effects.gene_id.ne(""), ["gene_id", "program", "knockdown_beta", "p", "q_all_gene_program_tests"]]
    if te.duplicated(["gene_id", "program"]).any():
        raise ValueError("Ambiguous stable-ID perturbation effects")
    te = te.rename(columns={"gene_id": "target_gene_id", "knockdown_beta": "target_knockdown_beta",
                           "p": "target_knockdown_p", "q_all_gene_program_tests": "target_knockdown_q"})
    links = links.merge(te, on=["target_gene_id", "program"], how="left", validate="many_to_one")
    ce = comp.merge(effects, on=["gene_id", "source_symbol"], how="left", validate="many_to_many")
    ce["tested"] = ce.p.notna()
    ce["significant"] = ce.q_all_gene_program_tests.le(.05)
    ce["signed_detail"] = [f"{s}:{b:.6g}:q={q:.6g}" if np.isfinite(q) else f"{s}:untested"
                           for s, b, q in zip(ce.tf_component, ce.knockdown_beta, ce.q_all_gene_program_tests)]
    cs = ce.loc[ce.program.notna()].groupby(["cell", "human_program_id", "program"]).agg(
        tf_components_tested=("tested", "sum"), tf_components_significant=("significant", "sum"),
        tf_component_perturbation_details=("signed_detail", lambda x: ";".join(x))).reset_index()
    totals = comp.groupby(["cell", "human_program_id"]).size().rename("tf_components_total").reset_index()
    links = links.merge(cs, on=["cell", "human_program_id", "program"], how="left", validate="many_to_one")
    links = links.merge(totals, on=["cell", "human_program_id"], how="left", validate="many_to_one")
    links["cell_evidence_scope"] = np.where(links.cell.eq("K562"), "same_cell_K562", "cross_context_K562")
    links["evidence_interpretation"] = "membership_not_variant_or_direct_edge_validation"
    write(links, out / "chain_program_evidence.tsv.gz")
    converg = convergence(chains, members, args, out)
    for path, digest in source_hashes.items():
        if sha(path) != digest:
            raise ValueError("Frozen input modified: " + path)
    dump(out / "input_sha256.json", source_hashes)
    summary = dict(status="complete", programs=60, program_loading_genes=len(covered_ids),
        perturbations_per_program=int(effects.groupby("program").size().min()),
        gene_program_tests=len(effects), candidate_chains=len(chains), chain_program_rows=len(links),
        mapped_tf_components=len(comp), prior_results_modified=False,
        program_rank_cutoffs=[100, 200, 300], convergence_tests="descriptive_no_enrichment_p_or_causal_FDR",
        convergence_rows=len(converg), coverage=node_stats.to_dict("records"))
    dump(out / "summary.json", summary)
    dump(out / "COMPLETE.json", {p.name: sha(p) for p in out.iterdir() if p.is_file()})
    print(json.dumps(summary, indent=2), flush=True)


def convergence(chains, members, args, out):
    eligibility = read(SOURCE / "evidence/all_projection_eligibility.tsv.gz", dtype=str)
    eligibility = eligibility.loc[eligibility.selected.eq("True")]
    needed = ["trait", "cell", "variant_key", "locus_id", "oversized", "gwas_beta_alt",
              "finemap_eligible_pip", "gctb_eligible_pip", "strong_genetic_support"]
    eligibility = eligibility[needed].drop_duplicates()
    if eligibility.duplicated(["trait", "cell", "variant_key"]).any():
        raise ValueError("Repeated trait/cell variant assignment")
    ok = chains.loc[chains.motif_screen_pass.eq("True") & chains.expressed_both_reps.eq("True")]
    edges = ok[["cell", "variant_key", "target_gene_id", "target_gene_symbol", "human_program_id"]].drop_duplicates()
    edges = edges.merge(eligibility, on=["cell", "variant_key"], validate="many_to_many")
    edges["tier"] = np.where(edges.strong_genetic_support.eq("True"), "P1", "P2")
    edges["region_scope"] = np.where(edges.oversized.eq("True"), "oversized_sensitivity", "ordinary_primary")
    write(edges, out / "trait_locus_target_links.tsv.gz")
    ld = read(LD, dtype=str)
    ordinary = edges.loc[edges.trait.ne("MCH")].copy()
    ordinary["unit_id"] = ordinary.locus_id
    ordinary["unit_definition"] = "clumped_region_cross_locus_LD_not_certified"
    pools = [ordinary]
    for threshold in ("0.1", "0.2"):
        match = ld.loc[ld.threshold.eq(threshold), ["locus_id", "unit_id"]]
        piece = edges.loc[edges.trait.eq("MCH")].merge(match, on="locus_id", how="left", validate="many_to_one")
        if piece.unit_id.isna().any():
            raise ValueError("MCH candidate locus lacks validated LD-unit assignment")
        piece["unit_definition"] = "MCH_validated_whole_locus_LD_r2_" + threshold
        pools.append(piece)
    edges = pd.concat(pools, ignore_index=True)
    m = members.rename(columns={"gene_id": "target_gene_id"})
    keys = ["trait", "cell", "region_scope", "unit_definition"]
    results = []
    for group_key, group in edges.groupby(keys):
        for panel in ("P1", "P1_P2"):
            data = group.loc[group.tier.eq("P1")] if panel == "P1" else group
            if data.empty:
                continue
            data = data.drop_duplicates(["variant_key", "target_gene_id", "unit_id"])
            measured = data.loc[data.target_gene_id.isin(set(m.target_gene_id))]
            joined = data.merge(m, on="target_gene_id")
            for cutoff in (100, 200, 300):
                selected = joined.loc[joined["rank"].le(cutoff)]
                for program, hits in selected.groupby("program"):
                    hit_variants = hits[["unit_id", "variant_key"]].drop_duplicates()
                    counts = hit_variants.groupby("unit_id").size().sort_values(ascending=False)
                    dominant = counts.index[0]
                    remaining = hits.loc[hits.unit_id.ne(dominant)]
                    chrom = hits.variant_key.str.split(":").str[0]
                    dominant_chrom = hit_variants.variant_key.str.split(":").str[0].value_counts().index[0]
                    other_chrom = hits.loc[chrom.ne(dominant_chrom)]
                    results.append(dict(zip(keys, group_key), panel=panel, top_n=cutoff,
                        program=program, program_label=hits.program_label.iloc[0],
                        panel_variants=data.variant_key.nunique(), panel_target_genes=data.target_gene_id.nunique(),
                        hit_variants=hits.variant_key.nunique(), hit_genes=hits.target_gene_id.nunique(),
                        hit_nominal_loci=hits.locus_id.nunique(), hit_units=hits.unit_id.nunique(),
                        hit_chromosomes=chrom.nunique(), dominant_unit=dominant,
                        dominant_unit_variant_share=float(counts.iloc[0] / counts.sum()),
                        remaining_units_after_drop1=remaining.unit_id.nunique(),
                        remaining_genes_after_drop1=remaining.target_gene_id.nunique(),
                        remaining_variants_after_drop1=remaining.variant_key.nunique(),
                        remaining_units_after_drop_chromosome=other_chrom.unit_id.nunique(),
                        genes=";".join(sorted(set(hits.target_gene_symbol))),
                        contributing_units=";".join(sorted(set(hits.unit_id))),
                        inference="descriptive_not_calibrated_enrichment"))
    frame = pd.DataFrame(results)
    write(frame, out / "cross_locus_program_convergence.tsv.gz")
    primary = frame.loc[frame.cell.eq("K562") & frame.region_scope.eq("ordinary_primary") & frame.top_n.eq(200)]
    write(primary, out / "K562_ordinary_top200_convergence.tsv")
    return frame


def gene_effects(args):
    out = args.run / "gene_pair_support"
    out.mkdir(exist_ok=False)
    verify_extraction(args.run, "gene_level_members")
    frozen = json.loads((args.run / "program_mapping/input_sha256.json").read_text())
    for path, digest in frozen.items():
        if sha(path) != digest:
            raise ValueError("Frozen candidate/network inputs changed before gene-pair analysis")
    raw = args.run / "resources/raw"
    _, by_id, _ = identifiers(raw)
    chains = read(SOURCE / "chains/all_candidate_chains.tsv.gz", dtype=str)
    comp = read(args.run / "program_mapping/tf_component_identifiers.tsv.gz", dtype=str)
    pairs = chains[["cell", "human_program_id", "target_gene_id"]].drop_duplicates().merge(
        comp, on=["cell", "human_program_id"], validate="many_to_many")
    pairs["target_source_symbol"] = pairs.target_gene_id.map(by_id).fillna("")
    unique = pairs[["gene_id", "source_symbol", "target_gene_id", "target_source_symbol"]].drop_duplicates()
    gene_dir = raw / "data/Perturbseq/geneLevel/K562GW"
    p_header = read(gene_dir / "limma_P_sum.txt", nrows=0).columns.tolist()
    beta_header = read(gene_dir / "limma_logFC_sum.txt", nrows=0).columns.tolist()
    if p_header != beta_header or p_header[0] != "GENE":
        raise ValueError("Unaligned perturbation matrix columns")
    cols = ["GENE"] + sorted(set(unique.source_symbol).intersection(p_header[1:]))
    matrices = {}
    row_headers = None
    for kind, name in (("p", "limma_P_sum.txt"), ("log2fc", "limma_logFC_sum.txt")):
        data = read(gene_dir / name, usecols=cols, index_col=0)
        data.index = data.index.astype(str).str.replace(r"\.\d+$", "", regex=True)
        data = data.apply(pd.to_numeric, errors="coerce")
        if not data.index.is_unique:
            raise ValueError("Repeated measured target symbol")
        if row_headers is None:
            row_headers = data.index
        elif not data.index.equals(row_headers):
            raise ValueError("Unaligned expression matrix rows")
        matrices[kind] = data
    records = []
    for row in unique.itertuples(index=False):
        target_key = row.target_gene_id if row.target_gene_id in row_headers else row.target_source_symbol
        tested = row.source_symbol in matrices["p"].columns and target_key in row_headers
        p = matrices["p"].at[target_key, row.source_symbol] if tested else np.nan
        beta = matrices["log2fc"].at[target_key, row.source_symbol] if tested else np.nan
        records.append(dict(gene_id=row.gene_id, source_symbol=row.source_symbol, target_gene_id=row.target_gene_id,
            target_source_symbol=row.target_source_symbol, gene_pair_measured=tested,
            target_matrix_identifier=target_key if tested else "",
            target_identifier_basis=("stable_ensembl_id" if target_key == row.target_gene_id else "unique_v41_symbol") if tested else "unmapped",
            knockdown_target_log2fc=beta, knockdown_target_p=p,
            assay_status="measured" if tested else "TF_or_target_not_measured_or_identifier_unresolved"))
    support = pd.DataFrame(records)
    k562_pairs = set(map(tuple, pairs.loc[pairs.cell.eq("K562"), ["gene_id", "target_gene_id"]].to_numpy()))
    support["in_K562_candidate_family"] = [tuple(x) in k562_pairs for x in support[["gene_id", "target_gene_id"]].to_numpy()]
    support["q_K562_candidate_pairs"] = np.nan
    mask = support.in_K562_candidate_family
    support.loc[mask, "q_K562_candidate_pairs"] = bh(support.loc[mask, "knockdown_target_p"])
    support["q_all_three_cell_candidate_pairs"] = bh(support.knockdown_target_p)
    support["self_knockdown"] = support.gene_id.eq(support.target_gene_id)
    write(support, out / "unique_candidate_TF_target_perturbations.tsv.gz")
    pairs = pairs.merge(support, on=["gene_id", "source_symbol", "target_gene_id", "target_source_symbol"], validate="many_to_one")
    pairs["cell_evidence_scope"] = np.where(pairs.cell.eq("K562"), "same_cell_K562", "cross_context_K562")
    pairs["not_direct_CRE_or_allelic_validation"] = True
    write(pairs, out / "candidate_TF_component_target_support.tsv.gz")
    counts = pairs.groupby(["cell", "human_program_id", "target_gene_id"]).agg(
        tf_components_total=("gene_id", "size"), tf_components_measured=("gene_pair_measured", "sum"),
        target_perturbation_details=("assay_status", lambda x: ";".join(x))).reset_index()
    sig = pairs.q_K562_candidate_pairs.le(.05) & ~pairs.self_knockdown
    pairs["significant_K562_family"] = sig & pairs.cell.eq("K562")
    sig_counts = pairs.groupby(["cell", "human_program_id", "target_gene_id"]).significant_K562_family.sum().rename("significant_components")
    counts = counts.merge(sig_counts.reset_index(), on=["cell", "human_program_id", "target_gene_id"], validate="one_to_one")
    annotated = chains.merge(counts, on=["cell", "human_program_id", "target_gene_id"], validate="many_to_one")
    if len(annotated) != len(chains) or not annotated.chain_id.equals(chains.chain_id):
        raise ValueError("Frozen candidate chain order/rows changed")
    write(annotated, out / "all_candidate_chains_external_pair_support.tsv.gz")
    p1 = annotated.loc[annotated.cell.eq("K562") & annotated.primary_ordinary_priority.str.startswith("P1")]
    write(p1, out / "K562_P1_external_pair_summary.tsv.gz")
    summary = dict(status="complete", candidate_unique_pairs=len(support),
        measured_expression_genes=len(row_headers), measured_perturbation_columns=len(p_header) - 1,
        measured_pairs=int(support.gene_pair_measured.sum()), K562_unique_pairs=int(mask.sum()),
        K562_measured_pairs=int((mask & support.gene_pair_measured).sum()),
        K562_significant_nonself_pairs=int((mask & support.q_K562_candidate_pairs.le(.05) & ~support.self_knockdown).sum()),
        K562_P1_variants=p1.variant_key.nunique(),
        K562_P1_variants_with_significant_component=p1.loc[p1.significant_components.gt(0), "variant_key"].nunique(),
        prior_results_modified=False, interpretation="Total gene-knockdown effects; not direct, CRE-specific or variant-specific validation")
    for path, digest in frozen.items():
        if sha(path) != digest:
            raise ValueError("Frozen inputs changed during gene-pair analysis")
    # A second implementation independently verifies the tested-family correction.
    from scipy.stats import false_discovery_control
    numeric = support.knockdown_target_p.notna()
    np.testing.assert_allclose(support.loc[numeric, "q_all_three_cell_candidate_pairs"],
        false_discovery_control(support.loc[numeric, "knockdown_target_p"].to_numpy()), rtol=1e-10, atol=1e-14)
    numeric_primary = numeric & mask
    np.testing.assert_allclose(support.loc[numeric_primary, "q_K562_candidate_pairs"],
        false_discovery_control(support.loc[numeric_primary, "knockdown_target_p"].to_numpy()), rtol=1e-10, atol=1e-14)
    summary["independent_q_recalculation_passed"] = True
    summary["frozen_input_sha256_verified"] = True
    dump(out / "summary.json", summary)
    dump(out / "COMPLETE.json", {p.name: sha(p) for p in out.iterdir() if p.is_file()})
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--stage", choices=["programs", "gene-effects"], required=True)
    args = parser.parse_args()
    (map_programs if args.stage == "programs" else gene_effects)(args)
