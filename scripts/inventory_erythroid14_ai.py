#!/usr/bin/env python3
"""Exact-key candidate AI inventory; no inference, cross-cell borrowing or voting."""

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd


ALPHA_COLUMNS = ["alphagenome_local_k562_" + name + "_raw"
                 for name in ("atac", "dnase", "chip_tf", "chip_histone")]
ALPHA_LENGTHS = (1, 1, 306, 10)
SUPPLEMENTS = (
    "erythroid14_gwfm_missing_local_alphagenome_20260920",
    "erythroid14_gwfm_held45_dual_local_alphagenome_20260920",
    "erythroid14_gwfm_missing_rs84_local_alphagenome_20260920",
    "erythroid14_gwfm_missing_opentargets7_local_alphagenome_20260920",
)


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(2**20), b""):
            result.update(block)
    return result.hexdigest()


def load_alpha(base, targets, output):
    available, conditional, unavailable, diagnostics = defaultdict(list), defaultdict(list), {}, []
    old = base / "annotation_archive_20260919/erythroid14_gwfm_pip01_alphagenome_20260919/pip_gt_0_1_with_alphagenome.parquet"
    frame = pd.read_parquet(old, columns=["variant_key", "has_local_alphagenome"] + ALPHA_COLUMNS)
    frame = frame.loc[frame.variant_key.isin(targets) & frame.has_local_alphagenome].drop_duplicates("variant_key")
    for row in frame.to_dict("records"):
        arrays = [np.asarray(row[col], dtype=float) for col in ALPHA_COLUMNS]
        if all(len(a) == n and np.isfinite(a).all() for a, n in zip(arrays, ALPHA_LENGTHS)):
            available[row["variant_key"]].append(str(old))
    diagnostics.append(dict(source=str(old), status="matching_candidate_lists_validated", matched=len(frame)))
    for label in SUPPLEMENTS:
        root = base / label
        manifest_path = root / "manifest.json"
        if not manifest_path.exists():
            diagnostics.append(dict(source=str(root), status="source_missing", matched=0))
            continue
        manifest = json.loads(manifest_path.read_text())
        manifest_hash = digest(manifest_path)
        metadata = pd.read_parquet(root / "variant_metadata.parquet")
        expected_metadata = manifest.get("files", {}).get("variant_metadata.parquet")
        assert expected_metadata is None or digest(root / "variant_metadata.parquet") == expected_metadata
        assert metadata.index.is_unique and len(metadata) == manifest["n_variants"]
        metadata["canonical_ai_key"] = (metadata.chrom.astype(str).str.removeprefix("chr") + ":"
                                        + metadata.pos.astype(int).astype(str) + ":" + metadata.ref + ">" + metadata.alt)
        indels = metadata.ref.str.len().ne(1) | metadata.alt.str.len().ne(1)
        if indels.any():
            folder = output / "normalization" / label
            folder.mkdir(parents=True)
            payload = metadata.loc[indels, ["chrom", "pos", "ref", "alt"]].copy()
            payload["input_index"] = payload.index
            payload.to_csv(folder / "input.tsv", sep="\t", index=False)
            subprocess.run([
                "/__vartfbridge__/shared/software/Miniconda3/bin/python",
                str(Path(__file__).with_name("normalize_ai_inventory_indels.py")),
                "--input", str(folder / "input.tsv"), "--out", str(folder), "--base", str(base),
            ], check=True)
            valid = pd.read_csv(folder / "normalized.tsv", sep="\t")
            metadata.loc[indels, "canonical_ai_key"] = ""
            for row in valid.itertuples():
                metadata.loc[row.input_index, "canonical_ai_key"] = row.key
        # Legacy variant_key may be an unordered allele pair; never use it as an edit key.
        wanted = metadata.index[metadata.canonical_ai_key.isin(targets)]
        for key in metadata.loc[wanted, "canonical_ai_key"]:
            unavailable[key] = "metadata_found_but_completed_scores_unavailable"
        validated, incomplete = set(), 0
        for shard in range(manifest["n_shards"]):
            lo = len(metadata) * shard // manifest["n_shards"]
            hi = len(metadata) * (shard + 1) // manifest["n_shards"]
            shard_targets = set(int(x) for x in wanted if lo <= x < hi)
            if not shard_targets:
                continue
            folder = root / "shards" / f"{shard:03d}"
            complete_path = folder / "complete.json"
            if not complete_path.exists():
                incomplete += len(shard_targets)
                continue
            complete = json.loads(complete_path.read_text())
            assert complete["manifest_sha256"] == manifest_hash
            for name, checksum in complete["files"].items():
                path = folder / name
                with np.load(path) as data:
                    indices = data["indices"].astype(int)
                    mask = np.isin(indices, list(shard_targets))
                    if not mask.any():
                        continue
                    assert str(data["manifest_sha256"].item()) == manifest_hash
                    assert digest(path) == checksum
                    score = data["score"]
                    assert score.shape == (len(indices), 318)
                    finite = np.isfinite(score[mask]).all(axis=1)
                    for index, ok in zip(indices[mask], finite):
                        if not ok:
                            unavailable[metadata.loc[index, "canonical_ai_key"]] = "completed_output_nonfinite"
                            continue
                        row = metadata.loc[index]
                        key = row.canonical_ai_key
                        hypothesis = str(row.get("candidate_status", ""))
                        unresolved = any(word in hypothesis.lower() for word in ("dual", "ambiguous", "unresolved"))
                        (conditional if unresolved else available)[key].append(str(path))
                        validated.add(int(index))
            incomplete += len(shard_targets - validated)
        diagnostics.append(dict(source=str(root), status="matching_batches_hash_shape_finiteness_validated",
                                matched=len(validated), matched_metadata_rows=len(wanted), unavailable=incomplete,
                                metadata_key_rule="chr_pos_actual_REF_ALT_then_shared_reference_left_normalization",
                                manifest_sha256=manifest_hash))
    return available, conditional, unavailable, diagnostics


def main(args):
    root = args.run / "results"
    output = root / "ai_coverage"
    output.mkdir(exist_ok=False)
    selected = pd.read_csv(root / "evidence/selected_trait_variant_cell.tsv.gz", sep="\t", keep_default_na=False)
    chains = pd.read_csv(root / "chains/all_candidate_chains.tsv.gz", sep="\t", keep_default_na=False)
    source = args.base / "foodie702_four_models_20260924/outputs/primary_edit_scores.tsv.gz"
    scores = pd.read_csv(source, sep="\t", keep_default_na=False)
    assert set(scores.cell) == {"K562"}
    registry = sorted(set(zip(scores.model, scores.assay)))
    assert len(registry) == 6
    alpha, conditional_alpha, unavailable_alpha, diagnostics = load_alpha(args.base, set(selected.variant_key), output)
    groups = {(c, k, m, a): d for (c, k, m, a), d in scores.groupby(["cell", "match_key", "model", "assay"])}
    chain_keys = set(zip(chains.cell, chains.variant_key))
    long, candidates = [], []
    for (cell, key), genetic in selected.groupby(["cell", "variant_key"], sort=True):
        base = dict(cell=cell, variant_key=key, rsid=";".join(sorted(set(genetic.rsid) - {""})),
                    traits=";".join(sorted(set(genetic.trait))),
                    has_ordinary_support=bool(genetic.selected_primary_ordinary.any()),
                    has_oversized_support=bool(genetic.oversized.any()),
                    has_candidate_chain=(cell, key) in chain_keys)
        covered, robust, model_families = 0, 0, set()
        for model, assay in registry:
            group = groups.get((cell, key, model, assay), scores.iloc[:0])
            resolved = group.loc[group.interpretation.eq("resolved") & group.status.eq("ok")]
            ambiguous = resolved.edit_id.nunique() > 1
            numeric = resolved[["effect", "reverse_effect"]].apply(pd.to_numeric, errors="coerce")
            finite = np.isfinite(numeric).all(axis=1)
            usable = resolved.loc[finite] if not ambiguous else resolved.iloc[:0]
            status = ("not_available_in_this_cell" if cell != "K562" else
                      "exact_allele_not_in_audited_source" if group.empty else
                      "ambiguous_multiple_resolved_edits" if ambiguous else
                      "scored_resolved_finite" if not usable.empty else "unresolved_failed_or_nonfinite")
            direction_robust = False
            if not usable.empty:
                e = pd.to_numeric(usable.effect)
                r = pd.to_numeric(usable.reverse_effect)
                valid = (usable.orientation_sign_agrees.astype(str).eq("True")
                         & usable.position_sign_stable.astype(str).eq("True")
                         & e.ne(0) & np.sign(e).eq(np.sign(r)))
                direction_robust = bool(valid.any())
                covered += 1
                robust += int(direction_robust)
                model_families.add(model)
            long.append(dict(**base, model=model, assay=assay, availability=status,
                             source_path=str(source), matched_rows=len(group),
                             edit_ids=";".join(sorted(set(group.edit_id))),
                             direction_robust=direction_robust,
                             direction=";".join(sorted(set(usable.direction))),
                             orientation="forward_plus_reverse", position_stability_available=True))
        alpha_paths = alpha.get(key, []) if cell == "K562" else []
        conditional_paths = conditional_alpha.get(key, []) if cell == "K562" else []
        long.append(dict(**base, model="alphagenome_local", assay="ATAC_DNASE_CHIP_TF_CHIP_HISTONE_318_tracks",
                         availability="scored_resolved_finite" if alpha_paths else
                         "not_available_in_this_cell" if cell != "K562" else
                         "conditional_edit_hypothesis_not_counted" if conditional_paths else
                         unavailable_alpha.get(key, "exact_allele_not_in_audited_source"),
                         source_path=";".join(sorted(set(alpha_paths + conditional_paths))),
                         matched_rows=len(alpha_paths) + len(conditional_paths), edit_ids="",
                         direction_robust=False, direction="", orientation="forward_only",
                         position_stability_available=False))
        candidates.append(dict(**base, four_model_assays_available=covered, four_model_families_available=len(model_families),
                               robust_direction_assays=robust, local_alphagenome_available=bool(alpha_paths),
                               conditional_alphagenome_edit_available=bool(conditional_paths),
                               any_audited_same_cell_ai=covered > 0 or bool(alpha_paths)))
    long = pd.DataFrame(long)
    candidates = pd.DataFrame(candidates)
    assert not long.duplicated(["cell", "variant_key", "model", "assay"]).any()
    assert not candidates.duplicated(["cell", "variant_key"]).any()
    assert candidates.loc[candidates.cell.ne("K562"), "any_audited_same_cell_ai"].eq(False).all()
    assert len(candidates) == selected[["cell", "variant_key"]].drop_duplicates().shape[0]
    long.to_csv(output / "candidate_cell_model_assay.tsv.gz", sep="\t", index=False)
    candidates.to_csv(output / "candidate_cell_coverage.tsv.gz", sep="\t", index=False)
    candidates.loc[~candidates.any_audited_same_cell_ai].to_csv(output / "missing_same_cell_ai.tsv.gz", sep="\t", index=False)
    bycell = candidates.groupby("cell", as_index=False).agg(
        candidates=("variant_key", "size"), with_any_same_cell_ai=("any_audited_same_cell_ai", "sum"),
        with_four_models=("four_model_assays_available", lambda x: int(x.eq(6).sum())),
        with_local_alphagenome=("local_alphagenome_available", "sum"),
        with_candidate_chain=("has_candidate_chain", "sum"))
    bycell.to_csv(root / "summary/ai_coverage_by_cell.tsv", sep="\t", index=False)
    long.groupby(["cell", "model", "assay", "availability"], as_index=False).size().to_csv(
        root / "summary/ai_model_assay_status.tsv", sep="\t", index=False)
    result = dict(status="coverage_audit_passed_no_new_inference", unique_variants=candidates.variant_key.nunique(),
                  candidate_cell_rows=len(candidates), model_assay_rows=len(long), cells=bycell.to_dict("records"),
                  source_diagnostics=diagnostics, four_model_source=str(source), four_model_sha256=digest(source),
                  limitations="Bounded existing-source inventory, not exhaustive API/Atlas search. All audited molecular scores are K562. AlphaGenome forward-only availability is not robust-direction support or an independent vote.")
    (root / "summary/ai_coverage.json").write_text(json.dumps(result, indent=2) + "\n")
    (args.run / "COMPLETE.json").write_text(json.dumps(dict(
        status="completed_with_audits_not_causal_certification", traits=14,
        final_audit=str(root / "summary/final_audit.json"), ai_coverage=str(root / "summary/ai_coverage.json")
    ), indent=2) + "\n")
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--base", type=Path, required=True)
    main(parser.parse_args())
