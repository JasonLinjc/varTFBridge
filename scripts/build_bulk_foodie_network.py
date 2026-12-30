#!/usr/bin/env python3
"""Evidence-ranked bulk FOODIE chains; descriptive v1, not causal probabilities."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta

from run_motif_perturbation_pilot import load_pwms, score_batch, score_scalar


CELLS = ("K562", "GM12878", "HepG2")
TRAITS = ("MCH", "MCV", "RBCDW")
ACCESSIONS = dict(zip(CELLS, ("ENCFF976OKL", "ENCFF978BWG", "ENCFF775WBY")))
METHODS = {"FINEMAP": "finemap_pip", "GCTB": "gctb_PIP"}
SCORE_COLUMNS = ["ref_score", "alt_score", "delta_alt_ref", "modulation", "center_offset", "reverse_strand"]
CHAIN_KEY = ["cell", "variant_key", "footprint_id", "element_id", "human_program_id", "target_gene_id", "target_tss"]


def truth(value):
    if str(value).lower() in ("true", "1"):
        return True
    if str(value).lower() in ("false", "0"):
        return False
    raise ValueError(f"Invalid boolean {value!r}")


def strong_genetics(finemap, gctb):
    return (np.isfinite(finemap) and finemap >= .9) or (np.isfinite(gctb) and gctb >= .9) or (
        np.isfinite(finemap) and np.isfinite(gctb) and finemap >= .5 and gctb >= .5)


def tier(strong, motif, expressed):
    if motif and expressed:
        return "P1_strong_genetic_motif_expression" if strong else "P2_screen_genetic_motif_expression"
    return "P3_incomplete_motif_or_expression"


def spatial_match(pos0, ref_len, fp_start, fp_end, cre_start, cre_end, center):
    return (fp_start <= pos0 and pos0 + ref_len <= fp_end
            and cre_start <= pos0 and pos0 + ref_len <= cre_end
            and fp_start <= center < fp_end and cre_start <= center < cre_end)


def ai_summary(frame):
    """Model-family support, preserving within/between-family conflicts and missingness."""
    if frame.empty:
        return dict(ai_status="not_scored_in_this_cell", ai_models=0, ai_robust_models=0,
                    ai_direction="", ai_family_directions="", ai_nonrobust_rows=0)
    robust = frame.loc[
        frame.status.eq("ok") & frame.interpretation.eq("resolved")
        & frame.orientation_sign_agrees.map(truth) & frame.position_sign_stable.map(truth)
        & np.isfinite(frame.effect) & np.isfinite(frame.reverse_effect)
        & frame.effect.ne(0) & (np.sign(frame.effect) == np.sign(frame.reverse_effect))
    ]
    family = {}
    for model, group in robust.groupby("model"):
        signs = set(np.sign(group.effect))
        family[model] = "conflict" if len(signs) > 1 else "gain" if next(iter(signs)) > 0 else "loss"
    directions = set(family.values())
    conflict = "conflict" in directions or {"gain", "loss"} <= directions
    status = ("direction_conflict" if conflict else "multifamily_direction_concordant"
              if len(family) >= 2 else "single_family_direction_support" if family
              else "scored_without_robust_direction")
    return dict(ai_status=status, ai_models=frame.model.nunique(), ai_robust_models=len(family),
                ai_direction=next(iter(directions)) if len(directions) == 1 and not conflict else "",
                ai_family_directions=";".join(f"{k}:{v}" for k, v in sorted(family.items())),
                ai_nonrobust_rows=len(frame) - len(robust))


def score_worker(args):
    motif, pwm, keys, sequences, alts = args
    values = score_batch(sequences, alts, pwm)
    df = pd.DataFrame(values, columns=SCORE_COLUMNS)
    df.insert(0, "variant_key", keys)
    df.insert(1, "motif_id", motif)
    df["binding_fraction"] = np.maximum(values[:, 0], values[:, 1]) / pwm.max(axis=1).sum()
    return df


def main(args):
    out = args.out
    out.mkdir(parents=True, exist_ok=False)
    for name in ("scaffold", "evidence", "chains", "summary"):
        (out / name).mkdir()
    inputs = {}

    def read(path, **kwargs):
        path = Path(path)
        inputs[str(path)] = {"size_bytes": path.stat().st_size, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
        return pd.read_csv(path, sep="\t", keep_default_na=False, **kwargs)

    def write(df, relative):
        df.to_csv(out / relative, sep="\t", index=False)

    projection = args.projection or args.base / "foodie_three_cell_projection_20261021/results_v2"
    source = args.base / "foodie_three_cell_20261020"
    identity = read(projection / "identity/motif_identity.tsv").set_index("motif_id")
    resolved = identity.loc[identity.identity_status.eq("resolved")]
    assert len(resolved) == 953
    expression, links, assignments, reference_programs = {}, {}, {}, {}
    scaffolds = []
    expected_edges = dict(K562=181861, GM12878=225031, HepG2=168588)
    for cell in CELLS:
        parts = []
        for rep in ("rep1", "rep2", "mean"):
            df = read(source / "resources_v2/prepared" / f"{cell}.{rep}.transcripts.tsv")
            assert df.gene_id.str.startswith("ENSG").all()
            part = df.groupby("gene_id").tpm.sum().rename(rep)
            parts.append(part)
        exp = pd.concat(parts, axis=1)
        assert exp.notna().all().all()
        np.testing.assert_allclose(exp["mean"], (exp.rep1 + exp.rep2) / 2, atol=1e-8, rtol=1e-10)
        expression[cell] = exp
        write(exp.reset_index().assign(cell=cell), f"scaffold/{cell}.gene_expression.tsv.gz")
        path = source / "input" / f"{cell}.new_FOODIE_footprint_TF_motif_assignments.tsv.gz"
        if cell == "HepG2":
            path = source / "results/HepG2_motifs" / path.name
        assignment = read(path)
        assert assignment.footprint_id.is_unique
        assignments[cell] = assignment.set_index("footprint_id")
        link = read(source / "resources_v2/input" / f"{ACCESSIONS[cell]}.bed.gz")
        assert link.CellType.eq(cell).all() and link.Score.between(0, 1).all()
        assert not link.duplicated(["#chr", "start", "end", "TargetGeneEnsemblID", "TargetGeneTSS"]).any()
        links[cell] = {chrom: group for chrom, group in link.groupby("#chr")}
        edge_path = (args.frozen_scaffold / "scaffold" / f"{cell}.reference_network.tsv.gz"
                     if args.frozen_scaffold else
                     projection / "identity" / f"{cell}.harmonized_edges.tsv.gz")
        edge = read(edge_path)
        assert len(edge) == expected_edges[cell]
        # Independently rejoin every frozen edge to the specified DNase-only resource.
        check = edge.merge(link, left_on=["chrom", "element_start", "element_end", "target_gene_id", "target_tss"],
                           right_on=["#chr", "start", "end", "TargetGeneEnsemblID", "TargetGeneTSS"],
                           how="left", validate="many_to_one")
        assert check.Score.notna().all()
        np.testing.assert_allclose(check.re2g_score, check.Score, atol=1e-12, rtol=0)
        edge["target_tpm_rep1"] = edge.target_gene_id.map(exp.rep1)
        edge["target_tpm_rep2"] = edge.target_gene_id.map(exp.rep2)
        edge["target_expressed_both_reps"] = edge.target_tpm_rep1.ge(1) & edge.target_tpm_rep2.ge(1)
        write(edge, f"scaffold/{cell}.reference_network.tsv.gz")
        for fid, group in edge.loc[edge.identity_status.eq("resolved")].groupby("footprint_id"):
            programs = defaultdict(set)
            for row in group[["human_program_id", "supporting_motif_ids"]].drop_duplicates().itertuples(index=False):
                programs[row.human_program_id].update(row.supporting_motif_ids.split(";"))
            reference_programs[cell, fid] = dict(programs)
        scaffolds.append(dict(cell=cell, footprints=len(assignment), reference_edges=len(edge),
                              resolved_edges=int(edge.identity_status.eq("resolved").sum()),
                              gene_count=edge.target_gene_id.nunique(), re2g_accession=ACCESSIONS[cell]))
    print("Frozen scaffolds verified", flush=True)

    projections = []
    traits = tuple(args.traits)
    assert len(traits) == len(set(traits))
    for trait in traits:
        d = read(projection / trait / "variant_network_projection.tsv.gz")
        for col in ("finemap_pip", "gctb_PIP"):
            d[col] = pd.to_numeric(d[col], errors="coerce")
        for col in ("finemap_qc_screen", "gctb_qc_screen", "oversized"):
            d[col] = d[col].map(truth)
        assert not d.duplicated(["variant_key", "cell"]).any()
        region_mask = ~d.oversized if args.region_scope == "ordinary" else pd.Series(True, index=d.index)
        d["finemap_eligible_pip"] = d.finemap_pip.where(d.finemap_qc_screen & region_mask)
        d["gctb_eligible_pip"] = d.gctb_PIP.where(d.gctb_qc_screen & region_mask)
        d["ordinary_finemap_eligible_pip"] = d.finemap_pip.where(d.finemap_qc_screen & ~d.oversized)
        d["ordinary_gctb_eligible_pip"] = d.gctb_PIP.where(d.gctb_qc_screen & ~d.oversized)
        d["selected_primary_ordinary"] = (
            d.ordinary_finemap_eligible_pip.ge(.1) | d.ordinary_gctb_eligible_pip.ge(.1)
        )
        d["selected"] = d.finemap_eligible_pip.ge(.1) | d.gctb_eligible_pip.ge(.1)
        d["strong_genetic_support"] = [strong_genetics(f, g) for f, g in zip(d.finemap_eligible_pip, d.gctb_eligible_pip)]
        projections.append(d)
    all_projection = pd.concat(projections, ignore_index=True)
    write(all_projection, "evidence/all_projection_eligibility.tsv.gz")
    targets = all_projection.loc[all_projection.selected].copy()
    write(targets, "evidence/selected_trait_variant_cell.tsv.gz")
    variants = targets[["variant_key", "ref", "alt"]].drop_duplicates().set_index("variant_key")
    assert variants.index.is_unique
    pwms = load_pwms(args.pfms, set(resolved.index))
    inputs[str(args.pfms)] = {"sha256": hashlib.sha256(args.pfms.read_bytes()).hexdigest()}
    inputs[str(args.fasta)] = {"size_bytes": args.fasta.stat().st_size, "mtime_ns": args.fasta.stat().st_mtime_ns,
                               "note": "Previously audited hg38; not rehashed in full"}
    radius = max(50, max(len(pwm) for pwm in pwms.values()))
    fasta = Fasta(str(args.fasta), as_raw=True, sequence_always_upper=True)
    keys, sequences, alts, sequence_qc = [], [], [], []
    for key, row in variants.iterrows():
        chrom, pos, alleles = key.split(":")
        assert alleles == row.ref + ">" + row.alt
        pos0 = int(pos) - 1
        status = "unscored_indel" if len(row.ref) != 1 or len(row.alt) != 1 else "scored"
        if status == "scored":
            seq = fasta["chr" + chrom][max(0, pos0-radius):pos0+radius+1]
            if len(seq) != 2*radius+1 or set(seq) - set("ACGT"):
                status = "unscored_incomplete_or_ambiguous_sequence"
            elif seq[radius] != row.ref:
                status = "reference_mismatch"
            else:
                keys.append(key)
                sequences.append(seq)
                alts.append(row.alt)
        sequence_qc.append(dict(variant_key=key, status=status))
    fasta.close()
    assert not any(r["status"] == "reference_mismatch" for r in sequence_qc)
    write(pd.DataFrame(sequence_qc), "evidence/sequence_qc.tsv")
    jobs = [(motif, pwm, keys, sequences, alts) for motif, pwm in pwms.items()]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        scored = pd.concat(pool.map(score_worker, jobs, chunksize=8), ignore_index=True)
    assert len(scored) == len(keys) * len(resolved)
    assert not scored.duplicated(["variant_key", "motif_id"]).any()
    write(scored, "evidence/all_resolved_motif_allele_scores.tsv.gz")
    # Independent score oracle at fixed, non-result-selected positions.
    scalar_checks = 0
    for motif in ("MA0035.5", "MA0036.4", "MA0139.2"):
        for i in sorted(set((0, len(keys)//2, len(keys)-1))):
            actual = scored.loc[scored.variant_key.eq(keys[i]) & scored.motif_id.eq(motif), SCORE_COLUMNS].iloc[0]
            np.testing.assert_allclose(score_scalar(sequences[i], alts[i], pwms[motif]), actual, atol=1e-12, rtol=0)
            scalar_checks += 1
    score_index = {key: g.set_index("motif_id") for key, g in scored.groupby("variant_key")}
    print(f"Scored {len(keys)} SNVs across {len(pwms)} motifs; scalar checks passed", flush=True)

    ai = read(args.ai)
    for col in ("effect", "reverse_effect"):
        ai[col] = pd.to_numeric(ai[col], errors="coerce")
    write(ai.loc[ai.match_key.isin(variants.index)], "evidence/existing_ai_rows.tsv.gz")
    ai_groups = {(cell, key): group for (cell, key), group in ai.groupby(["cell", "match_key"])}
    target_groups = targets.groupby(["cell", "variant_key"], sort=True)
    rows, geometry, sensitivity = [], [], []
    for (cell, key), genetics in target_groups:
        assert genetics.raw_footprint_ids.nunique() == 1
        ref, alt = variants.loc[key, ["ref", "alt"]]
        chrom, pos, _ = key.split(":")
        chrom, pos0 = "chr" + chrom, int(pos)-1
        scores = score_index.get(key, pd.DataFrame())
        available_ai = ai_groups.get((cell, key), ai.iloc[:0])
        ai_info = ai_summary(available_ai)
        ai_info["ai_available_other_cells"] = ";".join(sorted({c for c, k in ai_groups if k == key and c != cell}))
        exp = expression[cell]
        link = links[cell].get(chrom, pd.DataFrame())
        direct = link.loc[link.start.le(pos0) & link.end.ge(pos0+len(ref))] if not link.empty else link
        strong = bool(genetics.strong_genetic_support.any())
        ordinary = genetics.loc[genetics.selected_primary_ordinary]
        ordinary_strong = any(strong_genetics(f, g) for f, g in zip(
            ordinary.ordinary_finemap_eligible_pip, ordinary.ordinary_gctb_eligible_pip
        ))
        ids = genetics.iloc[0].raw_footprint_ids.split(";")
        for fid in ids:
            fp = assignments[cell].loc[fid]
            ref_program = reference_programs.get((cell, fid), {})
            complete_fp = fp.Start <= pos0 and pos0+len(ref) <= fp.End
            hits = scores.iloc[:0] if not scores.empty else scores
            if not scores.empty:
                centers = pos0 + scores.center_offset
                hits = scores.loc[(centers >= fp.Start) & (centers < fp.End)] if complete_fp else scores.iloc[:0]
            for threshold in (.05, .1, .2):
                passing = hits.loc[hits.modulation.abs().ge(threshold) & hits.binding_fraction.ge(.5)] if not hits.empty else hits
                sensitivity.append(dict(cell=cell, variant_key=key, footprint_id=fid, threshold=threshold,
                                        qualifying_profiles=len(passing),
                                        qualifying_programs=resolved.loc[passing.index].human_program_id.nunique() if len(passing) else 0))
            extension = hits.loc[hits.modulation.abs().ge(.1) & hits.binding_fraction.ge(.5)] if not hits.empty else hits
            programs = {pid: set(motifs) for pid, motifs in ref_program.items()}
            for motif in extension.index:
                pid = resolved.loc[motif, "human_program_id"]
                programs.setdefault(pid, set()).add(motif)
            geometry.append(dict(cell=cell, variant_key=key, footprint_id=fid, full_ref_span_in_footprint=bool(complete_fp),
                                 direct_cre_gene_links=len(direct), reference_programs=len(ref_program),
                                 extended_programs=len(programs), ai_status=ai_info["ai_status"]))
            if not complete_fp:
                continue
            for pid, motif_ids in sorted(programs.items()):
                relevant = sorted(set(motif_ids) & set(resolved.index))
                assert relevant
                identity_row = resolved.loc[relevant[0]]
                assert resolved.loc[relevant].human_program_id.eq(pid).all()
                assert resolved.loc[relevant].human_ensembl_ids.nunique() == 1
                tf_ids = identity_row.human_ensembl_ids.split(";")
                tf_rep = [min(exp.loc[g, rep] if g in exp.index else np.nan for g in tf_ids)
                          if all(g in exp.index for g in tf_ids) else np.nan for rep in ("rep1", "rep2")]
                for linkrow in direct.to_dict("records"):
                    score_candidates = hits.loc[hits.index.intersection(relevant)] if not hits.empty else hits
                    if not score_candidates.empty:
                        centers = pos0 + score_candidates.center_offset
                        score_candidates = score_candidates.loc[(centers >= linkrow["start"]) & (centers < linkrow["end"])]
                    reference_supported = pid in ref_program
                    if not reference_supported and score_candidates.empty:
                        continue
                    best, best_motif = None, ""
                    if not score_candidates.empty:
                        preferred = score_candidates.loc[score_candidates.modulation.abs().ge(.1) & score_candidates.binding_fraction.ge(.5)]
                        rank = preferred if not preferred.empty else score_candidates
                        best_motif = rank.modulation.abs().sort_values(ascending=False, kind="stable").index[0]
                        best = rank.loc[best_motif]
                    motif_pass = bool(best is not None and abs(best.modulation) >= .1 and best.binding_fraction >= .5)
                    if not reference_supported and not motif_pass:
                        continue
                    gene = linkrow["TargetGeneEnsemblID"]
                    gene_rep = [exp.loc[gene, rep] if gene in exp.index else np.nan for rep in ("rep1", "rep2")]
                    expressed = all(np.isfinite(v) and v >= 1 for v in tf_rep + gene_rep)
                    row = dict(cell=cell, variant_key=key, rsid=";".join(sorted(set(genetics.rsid)-{""})),
                               ref=ref, alt=alt, footprint_id=fid, chrom=chrom, fp_start=int(fp.Start), fp_end=int(fp.End),
                               original_motif_status=fp.motif_assignment_status,
                               element_id=f"{chrom}:{linkrow['start']}-{linkrow['end']}",
                               element_start=linkrow["start"], element_end=linkrow["end"],
                               human_program_id=pid, human_tf_symbols=identity_row.human_tf_symbols,
                               motif_family=identity_row.motif_family, supporting_motif_ids=";".join(relevant),
                               reference_supported=reference_supported, origin="reference_supported" if reference_supported else "allele_extension",
                               target_gene_id=gene, target_gene_symbol=linkrow["TargetGene"], target_tss=linkrow["TargetGeneTSS"],
                               re2g_score=linkrow["Score"], re2g_accession=ACCESSIONS[cell],
                               tf_tpm_rep1=tf_rep[0], tf_tpm_rep2=tf_rep[1], target_tpm_rep1=gene_rep[0], target_tpm_rep2=gene_rep[1],
                               expressed_both_reps=expressed, motif_screen_pass=motif_pass, selected_motif_id=best_motif,
                               selected_motif_reference_supported=best_motif in ref_program.get(pid, set()),
                               allele_score_status="scored_center_in_fp_and_cre" if best is not None else "unscored_or_no_selected_center_in_fp_and_cre",
                               strong_genetic_support=strong, priority=tier(strong, motif_pass, expressed),
                               has_ordinary_genetic_support=not ordinary.empty,
                               primary_ordinary_strong_genetic_support=ordinary_strong,
                               primary_ordinary_priority=(tier(ordinary_strong, motif_pass, expressed)
                                                          if not ordinary.empty else "not_in_primary_ordinary"),
                               ordinary_supporting_traits=";".join(sorted(set(ordinary.trait))),
                               oversized_supporting_traits=";".join(sorted(set(genetics.loc[genetics.oversized, "trait"]))),
                               region_support_scope="ordinary_supported" if not ordinary.empty else "oversized_only_sensitivity",
                               traits=";".join(sorted(set(genetics.trait))), traits_n=genetics.trait.nunique(),
                               strongest_qc_pip=float(genetics[["finemap_eligible_pip", "gctb_eligible_pip"]].max().max()),
                               genetic_evidence=";".join(f"{r.trait}:FINEMAP={r.finemap_eligible_pip}:GCTB={r.gctb_eligible_pip}" for r in genetics.itertuples()),
                               target_status="predicted_not_validated", tf_binding_status="motif_hypothesis_not_identity_proof", **ai_info)
                    for col in SCORE_COLUMNS + ["binding_fraction"]:
                        row[col] = float(best[col]) if best is not None else np.nan
                    row["chain_id"] = hashlib.sha256("|".join(str(row[k]) for k in CHAIN_KEY).encode()).hexdigest()[:20]
                    rows.append(row)
    chains = pd.DataFrame(rows)
    assert len(chains) and not chains.duplicated(CHAIN_KEY).any() and chains.chain_id.is_unique
    chains["candidate_genes_at_variant_cell"] = chains.groupby(["cell", "variant_key"]).target_gene_id.transform("nunique")
    chains["candidate_tf_programs_at_variant_cell"] = chains.groupby(["cell", "variant_key"]).human_program_id.transform("nunique")
    chains = chains.sort_values(["priority", "strongest_qc_pip", "cell", "variant_key", "chain_id"], ascending=[True, False, True, True, True])
    write(chains, "chains/all_candidate_chains.tsv.gz")
    write(pd.DataFrame(geometry), "evidence/variant_footprint_geometry.tsv.gz")
    write(pd.DataFrame(sensitivity), "evidence/motif_threshold_sensitivity.tsv.gz")
    write(chains.loc[chains.priority.str.startswith("P1")], "chains/P1_candidates.tsv.gz")
    write(chains.loc[chains.priority.str.startswith("P2")], "chains/P2_candidates.tsv.gz")

    summaries = []
    for cell in CELLS:
        d = chains.loc[chains.cell.eq(cell)]
        for priority, group in d.groupby("priority"):
            summaries.append(dict(cell=cell, priority=priority, chains=len(group), variants=group.variant_key.nunique(),
                                  programs=group.human_program_id.nunique(), genes=group.target_gene_id.nunique(),
                                  multifamily_ai_variants=group.loc[group.ai_status.eq("multifamily_direction_concordant"), "variant_key"].nunique(),
                                  no_ai_variants=group.loc[group.ai_status.eq("not_scored_in_this_cell"), "variant_key"].nunique()))
    write(pd.DataFrame(summaries), "summary/priority_counts.tsv")
    write(pd.DataFrame(scaffolds), "summary/scaffold_counts.tsv")
    shortlist = []
    for (cell, key), group in chains.groupby(["cell", "variant_key"], sort=True):
        best = group.iloc[0]
        shortlist.append(dict(cell=cell, variant_key=key, rsid=best.rsid, priority=best.priority,
                              strongest_qc_pip=best.strongest_qc_pip, traits=best.traits,
                              chain_count=len(group), candidate_genes=";".join(sorted(set(group.target_gene_symbol))),
                              prioritized_genes=";".join(sorted(set(group.loc[group.priority.eq(best.priority), "target_gene_symbol"]))),
                              prioritized_tf_programs=";".join(sorted(set(group.loc[group.priority.eq(best.priority), "human_tf_symbols"]))),
                              ai_status=best.ai_status, ai_direction=best.ai_direction,
                              origin=";".join(sorted(set(group.origin)))))
    shortlist = pd.DataFrame(shortlist).sort_values(["priority", "strongest_qc_pip", "cell", "variant_key"], ascending=[True, False, True, True])
    write(shortlist, "chains/variant_cell_summary.tsv.gz")
    bounded = pd.concat([g.head(15) for _, g in shortlist.groupby("cell")])
    write(bounded, "summary/top15_variants_per_cell.tsv")

    # Deduplicate before weighting; one variant per TF program, regardless of genes/footprints.
    program_rows = []
    main_chains = chains.loc[chains.motif_screen_pass & chains.expressed_both_reps]
    mapping = main_chains[["cell", "variant_key", "human_program_id", "human_tf_symbols", "modulation"]].copy()
    mapping["abs_modulation"] = mapping.modulation.abs()
    mapping = mapping.groupby(["cell", "variant_key", "human_program_id", "human_tf_symbols"], as_index=False).abs_modulation.max()
    genetic_mapping = mapping.merge(targets, on=["cell", "variant_key"], validate="many_to_many")
    for method, col in (("FINEMAP", "finemap_eligible_pip"), ("GCTB", "gctb_eligible_pip")):
        d = genetic_mapping.loc[genetic_mapping[col].ge(.1)].copy()
        d["weighted_modulation"] = d[col] * d.abs_modulation
        for key, group in d.groupby(["trait", "cell", "human_program_id", "human_tf_symbols"]):
            regional = group.groupby("locus_id").weighted_modulation.sum()
            total = regional.sum()
            program_rows.append(dict(zip(["trait", "cell", "human_program_id", "human_tf_symbols"], key),
                                     method=method, variants=group.variant_key.nunique(), regions=len(regional),
                                     pip_mass=group[col].sum(), weighted_modulation=total,
                                     largest_region_share=regional.max()/total,
                                     effective_regions=total*total/(regional**2).sum(),
                                     dominant_region=regional.idxmax(), after_remove_largest=total-regional.max()))
    write(pd.DataFrame(program_rows), "summary/program_concentration.tsv")
    bycell = []
    for cell in CELLS:
        selected = targets.loc[targets.cell.eq(cell)]
        groups = all_projection.loc[all_projection.cell.eq(cell)]
        d = chains.loc[chains.cell.eq(cell)]
        bycell.append(dict(cell=cell, projected_trait_variant_rows=len(groups), selected_trait_variant_rows=len(selected),
                           selected_unique_variants=selected.variant_key.nunique(), chain_variants=d.variant_key.nunique(),
                           variants_without_complete_chain=len(set(selected.variant_key)-set(d.variant_key)),
                           no_matched_cell_ai=sum((cell, k) not in ai_groups for k in selected.variant_key.unique())))
    write(pd.DataFrame(bycell), "summary/coverage.tsv")
    sensitivity_df = pd.DataFrame(sensitivity)
    write(sensitivity_df.groupby(["cell", "threshold"])[["qualifying_profiles", "qualifying_programs"]].sum().reset_index(),
          "summary/threshold_sensitivity_counts.tsv")
    summary = dict(status="complete_unvalidated_biological_hypotheses", version="1.1.0", cells=list(CELLS), traits=list(traits),
                   region_scope=args.region_scope, frozen_scaffold=str(args.frozen_scaffold or ""),
                   selected_unique_variants=len(variants), selected_variant_cell_groups=target_groups.ngroups,
                   scored_snvs=len(keys), scored_motifs=len(pwms), allele_score_rows=len(scored),
                   sequence_status=pd.Series([r["status"] for r in sequence_qc]).value_counts().to_dict(),
                   scalar_checks=scalar_checks, chains=len(chains), distinct_chain_variants=chains.variant_key.nunique(),
                   priority_counts=summaries, coverage=bycell, scaffold=scaffolds,
                   limitations="Heuristic evidence tiers; no calibrated chain FDR, causal proof, new enrichment or matched-culture inference. AI K562-only.")
    (out / "summary/summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (out / "input_manifest.json").write_text(json.dumps(inputs, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--fasta", required=True, type=Path)
    parser.add_argument("--pfms", required=True, type=Path)
    parser.add_argument("--ai", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--projection", type=Path)
    parser.add_argument("--frozen-scaffold", type=Path,
                        help="Read the existing reference-network edges unchanged; revalidate rE2G and expression.")
    parser.add_argument("--traits", nargs="+", default=list(TRAITS))
    parser.add_argument("--region-scope", choices=["ordinary", "all"], default="ordinary")
    main(parser.parse_args())
