#!/usr/bin/env python3
"""Symmetric allele-motif/RNA/rE2G chain screen for FOODIE and DNase.

No new P1 assignments or calibrated enrichment tests. Existing AI and external
pair q-values are coverage annotations, not a fair independent group benchmark.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta

from compare_foodie_dnase import ANNOTATIONS, BedIndex, dump, sha
from run_motif_perturbation_pilot import load_pwms, score_batch, score_scalar


SCORE_COLUMNS = ["ref_score", "alt_score", "delta_alt_ref", "modulation", "center_offset", "reverse_strand"]


def same_trait_strong(g):
    f = pd.to_numeric(g.FINEMAP_qc_pip, errors="coerce")
    b = pd.to_numeric(g.GCTB_qc_pip, errors="coerce")
    return bool((f.ge(.9) | b.ge(.9) | (f.ge(.5) & b.ge(.5))).any())


def work(job):
    motif, pwm, keys, sequences, alts = job
    a = score_batch(sequences, alts, pwm)
    fraction = np.maximum(a[:, 0], a[:, 1]) / pwm.max(axis=1).sum()
    passing = (np.abs(a[:, 3]) >= .1) & (fraction >= .5)
    out = pd.DataFrame(a[passing], columns=SCORE_COLUMNS)
    out.insert(0, "variant_key", np.asarray(keys)[passing])
    out.insert(1, "motif_id", motif)
    out["binding_fraction"] = fraction[passing]
    checks = 0
    if motif in ("MA0035.5", "MA0036.4", "MA0139.2"):
        for i in sorted({0, len(keys) // 2, len(keys) - 1}):
            np.testing.assert_allclose(a[i], score_scalar(sequences[i], alts[i], pwm), atol=1e-12, rtol=0)
            checks += 1
    return out, checks


def ai_state(g):
    if g is None or g.empty:
        return "not_scored_in_existing_FOODIE_selected_AI", ""
    robust = g.loc[g.status.eq("ok") & g.interpretation.eq("resolved")
                   & g.orientation_sign_agrees & g.position_sign_stable
                   & g.effect.notna() & g.reverse_effect.notna()
                   & g.effect.ne(0) & (np.sign(g.effect) == np.sign(g.reverse_effect))]
    families = {}
    for model, sub in robust.groupby("model"):
        s = set(np.sign(sub.effect))
        families[model] = "conflict" if len(s) > 1 else "gain" if next(iter(s)) > 0 else "loss"
    directions = set(families.values())
    if "conflict" in directions or {"gain", "loss"} <= directions:
        return "direction_conflict", ""
    direction = next(iter(directions)) if len(directions) == 1 else ""
    return ("multifamily_direction_concordant" if len(families) >= 2 else
            "single_family_direction_support" if families else "scored_without_robust_direction"), direction


def main(args):
    run, base = args.run, args.base
    assert json.loads((run / "projection_COMPLETE.json").read_text())["status"] == "passed"
    out = run / "chains"
    out.mkdir(exist_ok=False)
    inputs = {}

    def read(path, **kw):
        inputs[str(path)] = dict(size_bytes=path.stat().st_size, sha256=sha(path))
        return pd.read_csv(path, sep="\t", keep_default_na=False, **kw)

    selected = read(run / "selected_14trait_variants.tsv.gz")
    selected.FINEMAP_qc_pip = pd.to_numeric(selected.FINEMAP_qc_pip, errors="coerce")
    selected.GCTB_qc_pip = pd.to_numeric(selected.GCTB_qc_pip, errors="coerce")
    # Include DHS-only candidates; SNVs are the defined allele-scoring main analysis.
    union = selected.loc[selected.is_snv & selected[list(ANNOTATIONS)].any(axis=1)].copy()
    unique = union.drop_duplicates("variant_key").sort_values("variant_key")
    identity = read(base / "foodie_three_cell_projection_20261021/results_v2/identity/motif_identity.tsv", dtype=str)
    identity = identity.loc[identity.identity_status.eq("resolved")].set_index("motif_id")
    assert len(identity) == 953
    expression = read(base / "foodie_erythroid14_projection_20261022/results/scaffold/K562.gene_expression.tsv.gz").set_index("gene_id")
    links = read(base / "foodie_three_cell_20261020/resources_v2/input/ENCFF976OKL.bed.gz")
    assert links.CellType.eq("K562").all()
    links_by_chr = {c: g for c, g in links.groupby("#chr")}
    ai = read(base / "foodie702_four_models_20260924/outputs/primary_edit_scores.tsv.gz")
    ai = ai.loc[ai.cell.eq("K562")]
    for col in ("effect", "reverse_effect"):
        ai[col] = pd.to_numeric(ai[col], errors="coerce")
    ai_groups = {k: g for k, g in ai.groupby("match_key")}
    pairs = read(base / "foodie_ota_perturbseq_20261025/gene_pair_support/unique_candidate_TF_target_perturbations.tsv.gz")
    assert not pairs.duplicated(["gene_id", "target_gene_id"]).any()
    pair_index = {(r.gene_id, r.target_gene_id): r for r in pairs.itertuples()}
    old_path = base / "foodie_erythroid14_projection_20261022/results/chains/all_candidate_chains.tsv.gz"
    old = read(old_path, dtype=str)
    old_k = old.loc[old.cell.eq("K562")]
    old_strong = set(old_k.loc[old_k.primary_ordinary_priority.str.startswith("P1"), "variant_key"])
    indexes = {name: BedIndex(run / "annotations" / f"{name}.bed") for name in ANNOTATIONS}
    pwms = load_pwms(args.pfms, set(identity.index))
    inputs[str(args.pfms)] = dict(sha256=sha(args.pfms))
    inputs[str(args.fasta)] = dict(size_bytes=args.fasta.stat().st_size,
                                   mtime_ns=args.fasta.stat().st_mtime_ns,
                                   note="previously audited hg38; SNP reference rechecked here")
    radius = max(50, max(map(len, pwms.values())))
    fa = Fasta(str(args.fasta), as_raw=True, sequence_always_upper=True)
    keys, sequences, alts, qc = [], [], [], []
    for r in unique.itertuples():
        chrom, pos, alleles = r.variant_key.split(":")
        assert alleles == r.ref + ">" + r.alt
        p = int(pos) - 1
        seq = fa["chr" + chrom][max(0, p - radius):p + radius + 1]
        status = "scored" if len(seq) == 2 * radius + 1 and not set(seq) - set("ACGT") else "ambiguous_or_edge_sequence"
        if status == "scored":
            assert seq[radius] == r.ref, r.variant_key
            keys.append(r.variant_key)
            sequences.append(seq)
            alts.append(r.alt)
        qc.append(dict(variant_key=r.variant_key, status=status))
    fa.close()
    pd.DataFrame(qc).to_csv(out / "sequence_qc.tsv", sep="\t", index=False)
    assert keys
    print(f"Scoring {len(keys)} annotation-union SNVs across {len(pwms)} resolved motifs", flush=True)
    jobs = [(m, pwm, keys, sequences, alts) for m, pwm in pwms.items()]
    frames, scalar_checks = [], 0
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for n, (frame, checks) in enumerate(pool.map(work, jobs, chunksize=4), 1):
            frames.append(frame)
            scalar_checks += checks
            if n % 100 == 0:
                print(f"Scored {n}/{len(jobs)} motifs", flush=True)
    scores = pd.concat(frames, ignore_index=True)
    assert not scores.duplicated(["variant_key", "motif_id"]).any()
    scores.to_csv(out / "passing_allele_motif_scores.tsv.gz", sep="\t", index=False)
    score_groups = {k: g for k, g in scores.groupby("variant_key")}
    meta = []
    for key, g in union.groupby("variant_key"):
        ordinary = g.loc[~g.oversized]
        flags = g.iloc[0][list(ANNOTATIONS) + ["group_core", "group_10"]].to_dict()
        meta.append(dict(variant_key=key, rsid=";".join(sorted(set(g.rsid) - {""})),
                         traits=";".join(sorted(set(g.trait))), ordinary_traits=";".join(sorted(set(ordinary.trait))),
                         ordinary_selected=not ordinary.empty, ordinary_strong=same_trait_strong(ordinary),
                         any_scope_strong=same_trait_strong(g), original_K562_P1=key in old_strong,
                         ai_status=ai_state(ai_groups.get(key))[0], ai_direction=ai_state(ai_groups.get(key))[1],
                         **flags))
    meta = pd.DataFrame(meta).set_index("variant_key")
    meta.to_csv(out / "variant_review_metadata.tsv.gz", sep="\t")
    chain_rows = []
    geometry = []
    for key, g in union.groupby("variant_key"):
        c, p, _ = key.split(":")
        c, p = "chr" + c, int(p) - 1
        s = score_groups.get(key)
        link = links_by_chr.get(c)
        if s is None or link is None:
            continue
        direct = link.loc[link.start.le(p) & link.end.gt(p)]
        for annotation, idx in indexes.items():
            bounds = idx.bounds(c, p)
            if bounds is None:
                continue
            centers = p + s.center_offset
            passing = s.loc[centers.ge(bounds[0]) & centers.lt(bounds[1])].copy()
            if passing.empty:
                continue
            passing["human_program_id"] = passing.motif_id.map(identity.human_program_id)
            geometry.append(dict(variant_key=key, annotation=annotation, start=bounds[0], end=bounds[1],
                                 passing_motifs=len(passing), direct_cre_links=len(direct)))
            for lr in direct.to_dict("records"):
                center = p + passing.center_offset
                within = passing.loc[center.ge(lr["start"]) & center.lt(lr["end"])]
                for program, profiles in within.groupby("human_program_id"):
                    best = profiles.iloc[np.abs(profiles.modulation).to_numpy().argmax()]
                    ident = identity.loc[best.motif_id]
                    tf_ids = ident.human_ensembl_ids.split(";")
                    target = lr["TargetGeneEnsemblID"]
                    ids = tf_ids + [target]
                    expr = all(i in expression.index and expression.loc[i, "rep1"] >= 1
                               and expression.loc[i, "rep2"] >= 1 for i in ids)
                    if not expr:
                        continue
                    components, significant = [], 0
                    for tf in tf_ids:
                        pair = pair_index.get((tf, target))
                        q = pd.to_numeric(pair.q_K562_candidate_pairs, errors="coerce") if pair else np.nan
                        # Pandas may yield numpy.bool_; explicit string conversion avoids false negatives.
                        measured = pair is not None and str(pair.gene_pair_measured) == "True"
                        sig = bool(measured and str(pair.in_K562_candidate_family) == "True"
                                   and str(pair.self_knockdown) == "False" and np.isfinite(q) and q <= .05)
                        significant += int(sig)
                        components.append(dict(tf_gene_id=tf, prior_candidate_family=pair is not None,
                                               measured=measured, old_K562_q=float(q) if np.isfinite(q) else None,
                                               significant_in_old_family=sig))
                    row = dict(variant_key=key, annotation=annotation, human_program_id=program,
                               human_tf_symbols=ident.human_tf_symbols, human_ensembl_ids=ident.human_ensembl_ids,
                               target_gene_id=target, target_gene_symbol=lr["TargetGene"], target_tss=lr["TargetGeneTSS"],
                               chrom=c, annotation_start=bounds[0], annotation_end=bounds[1],
                               element_start=lr["start"], element_end=lr["end"], re2g_score=lr["Score"],
                               selected_motif_id=best.motif_id, supporting_motif_ids=";".join(sorted(profiles.motif_id)),
                               motif_origin="symmetric_SNP_spanning_scan_no_method_specific_reference_prior",
                               binding_status="hypothesis_not_TF_identity_proof", target_status="predicted_not_validated",
                               existing_pair_family_significant_components=significant,
                               pair_components=json.dumps(components), **meta.loc[key].to_dict())
                    row.update({col: best[col] for col in SCORE_COLUMNS + ["binding_fraction"]})
                    chain_rows.append(row)
    chains = pd.DataFrame(chain_rows)
    assert len(chains)
    ck = ["variant_key", "annotation", "human_program_id", "target_gene_id", "target_tss", "element_start", "element_end"]
    assert not chains.duplicated(ck).any()
    chains.to_csv(out / "symmetric_candidate_chains.tsv.gz", sep="\t", index=False)
    pd.DataFrame(geometry).to_csv(out / "motif_geometry.tsv.gz", sep="\t", index=False)
    counts = []
    for scope, d in (("all", chains), ("ordinary", chains.loc[chains.ordinary_selected])):
        for name, g in d.groupby("annotation"):
            counts.append(dict(scope=scope, annotation=name, variants=g.variant_key.nunique(), chains=len(g),
                               strong_genetic_variants=g.loc[g.ordinary_strong if scope == "ordinary" else g.any_scope_strong, "variant_key"].nunique(),
                               original_P1_variants=g.loc[g.original_K562_P1, "variant_key"].nunique(),
                               AI_covered_variants=g.loc[~g.ai_status.str.startswith("not_scored"), "variant_key"].nunique(),
                               old_family_supported_variants=g.loc[g.existing_pair_family_significant_components.gt(0), "variant_key"].nunique()))
    pd.DataFrame(counts).to_csv(run / "summary/chain_counts.tsv", sep="\t", index=False)
    # Bounded review includes strong ordinary variants; no automatic tier upgrades.
    panel = []
    for key, g in chains.loc[chains.ordinary_selected & chains.ordinary_strong].groupby("variant_key"):
        summary = meta.loc[key].to_dict()
        summary.update(variant_key=key, annotations=";".join(sorted(set(g.annotation))),
                       candidate_TFs=";".join(sorted(set(g.human_tf_symbols))),
                       candidate_genes=";".join(sorted(set(g.target_gene_symbol))),
                       pair_support_in_previous_family=bool(g.existing_pair_family_significant_components.gt(0).any()))
        panel.append(summary)
    pd.DataFrame(panel).to_csv(out / "strong_ordinary_variant_review.tsv", sep="\t", index=False)
    # Preserve every same-trait PIP/QC row separately; no cross-trait maxima in review.
    selected.loc[selected.variant_key.isin(chains.variant_key)].to_csv(out / "chain_14trait_genetic_rows.tsv.gz", sep="\t", index=False)
    dump(out / "input_manifest.json", inputs)
    dump(out / "COMPLETE.json", dict(status="passed", scored_union_SNVS=len(keys), resolved_motifs=len(pwms),
         scalar_checks=scalar_checks, passing_motif_rows=len(scores), symmetric_chains=len(chains),
         strong_ordinary_review_variants=len(panel), same_trait_strong_rule=True,
         old_results_unmodified=sha(old_path) == inputs[str(old_path)]["sha256"],
         AI_selection_biased=True, expanded_pair_family_not_retested=True,
         candidate_counts_not_independent_across_14_traits=True,
         method_specific_reference_prior_used=False))
    print((out / "COMPLETE.json").read_text(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--base", type=Path, default=Path("/__vartfbridge__/work/varTFBridge"))
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--fasta", type=Path, default=Path("/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa"))
    p.add_argument("--pfms", type=Path, default=Path("/__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt"))
    main(p.parse_args())
