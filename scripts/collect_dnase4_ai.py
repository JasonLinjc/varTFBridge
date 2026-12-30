#!/usr/bin/env python3
"""Validate identical AI inference and retain endpoint-specific robustness."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


MODELS = ("chrombpnet", "cherimoya", "legnet", "malinois")


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda: f.read(2**20), b""):
            h.update(b)
    return h.hexdigest()


def summarize_contexts(frame):
    """Legacy forward-position/central-RC rules plus an explicit all-context check."""
    primary = frame.loc[frame["shift"].eq(0) & frame.orientation.eq("forward")].copy()
    reverse = frame.loc[frame["shift"].eq(0) & frame.orientation.eq("reverse"),
                        ["edit_id", "model", "assay", "effect"]].rename(columns={"effect": "reverse_effect"})
    primary = primary.merge(reverse, on=["edit_id", "model", "assay"], validate="one_to_one")
    primary["orientation_sign_agrees"] = np.sign(primary.effect) == np.sign(primary.reverse_effect)
    primary["orientation_mean_effect"] = (primary.effect + primary.reverse_effect) / 2
    positions = frame.loc[frame.orientation.eq("forward")].groupby(["edit_id", "model", "assay"]).effect.agg(["min", "max", "count"]).reset_index()
    positions = positions.rename(columns={"min": "position_effect_min", "max": "position_effect_max", "count": "position_contexts"})
    primary = primary.merge(positions, on=["edit_id", "model", "assay"], validate="one_to_one")
    primary["position_sign_stable"] = ((primary.position_effect_min > 0) & (primary.position_effect_max > 0)) | ((primary.position_effect_min < 0) & (primary.position_effect_max < 0))
    all_context = frame.groupby(["edit_id", "model", "assay"]).effect.agg(["min", "max", "count"]).reset_index()
    all_context = all_context.rename(columns={"min": "all_context_effect_min", "max": "all_context_effect_max", "count": "all_contexts"})
    primary = primary.merge(all_context, on=["edit_id", "model", "assay"], validate="one_to_one")
    primary["all_context_sign_stable"] = ((primary.all_context_effect_min > 0) & (primary.all_context_effect_max > 0)) | ((primary.all_context_effect_min < 0) & (primary.all_context_effect_max < 0))
    primary["position_robustness_assessed"] = primary.position_contexts.gt(1)
    primary["legacy_robust"] = (primary.orientation_sign_agrees & primary.position_sign_stable
                                 & primary.effect.ne(0) & primary.reverse_effect.ne(0))
    primary["endpoint"] = np.where(primary.model.isin(["legnet", "malinois"]), "reporter", "accessibility")
    return primary


def direction_set(frame, require_robust=False):
    if require_robust:
        frame = frame.loc[frame.legacy_robust]
    signs = set(np.sign(frame.effect))
    if not signs:
        return "no_robust_direction"
    if 1 in signs and -1 in signs:
        return "conflict"
    if signs == {0}:
        return "neutral"
    if 0 in signs:
        return "mixed_neutral_and_nonzero"
    return "gain" if 1 in signs else "loss"


def main(a):
    r = a.run
    manifest = json.loads((r / "metadata/input_manifest.json").read_text())
    assert sha(r / "inputs/sequences.json.gz") == manifest["sequences_sha256"]
    for p, expected in manifest["old_results_sha256"].items():
        assert sha(p) == expected
    expected_old = json.loads((a.base / "foodie702_four_models_20260924/metadata/summary.json").read_text())["models"]
    edits = pd.read_csv(r / "inputs/edits.tsv", sep="\t", keep_default_na=False)
    assert len(edits) == 6 and edits.match_key.is_unique
    frames, checkpoints = [], {}
    for model in MODELS:
        assert (r / "outputs" / f"{model}.success").exists()
        md = json.loads((r / "metadata" / f"{model}.json").read_text())
        f = pd.read_csv(r / "outputs" / f"{model}.tsv.gz", sep="\t")
        assert md["status"] == "complete" and md["edits"] == 6
        assert md["input_sha256"] == manifest["sequences_sha256"] and md["output_sha256"] == sha(r / "outputs" / f"{model}.tsv.gz")
        assert f.status.eq("ok").all() and set(f.edit_id) == set(edits.edit_id)
        assert not f.duplicated(["edit_id", "assay", "shift", "orientation"]).any()
        assert np.isfinite(f[["effect", "ref_prediction", "alt_prediction"]].to_numpy()).all()
        for assay, g in f.groupby("assay"):
            expected_shifts = {0} if model in ("chrombpnet", "cherimoya") else {0, -20, 20}
            for _, sub in g.groupby("edit_id"):
                assert set(zip(sub["shift"], sub.orientation)) == {(s, o) for s in expected_shifts for o in ("forward", "reverse")}
        assert all(x["identical_allele_zero_effect"] and x["batch_consistency"] for x in md["validation"])
        old_provenance = {x["assay"]: x for x in expected_old[model]["provenance"]}
        for p in md["provenance"]:
            old = old_provenance[p["assay"]]
            assert p["model_sha256"] == old["model_sha256"]
            if "config_sha256" in p:
                assert p["config_sha256"] == old["config_sha256"]
            assert p["input_length"] == old["input_length"]
            checkpoints[model + ":" + p["assay"]] = p["model_sha256"]
        frames.append(f)
    scores = pd.concat(frames, ignore_index=True)
    assert len(scores) == manifest["expected_all_context_rows"]
    primary = summarize_contexts(scores)
    primary = primary.merge(edits[["edit_id", "role"]], on="edit_id", validate="many_to_one")
    assert len(primary) == manifest["expected_all_primary_scores"]
    old = pd.read_csv(r / "inputs/old_sentinel_primary_scores.tsv", sep="\t")
    sentinel = primary.loc[primary.role.eq("frozen_score_sentinel")].merge(old, on=["match_key", "model", "assay"], suffixes=("_new", "_old"), validate="one_to_one")
    assert len(sentinel) == 12
    regressions = []
    for (model, assay), g in sentinel.groupby(["model", "assay"]):
        differences = {}
        for col in ("ref_prediction", "alt_prediction", "effect", "reverse_effect"):
            new, previous = g[col + "_new"].to_numpy(), g[col + "_old"].to_numpy()
            np.testing.assert_allclose(new, previous, rtol=1e-4, atol=1e-5)
            differences[col] = float(np.abs(new - previous).max())
        assert g.orientation_sign_agrees_new.equals(g.orientation_sign_agrees_old)
        assert g.position_sign_stable_new.equals(g.position_sign_stable_old)
        regressions.append(dict(model=model, assay=assay, max_absolute_differences=differences, passed=True))
    # Output native effects, not within-four-candidate percentiles or cross-model averages.
    scores.to_csv(r / "outputs/all_model_contexts.tsv.gz", sep="\t", index=False)
    primary.to_csv(r / "outputs/primary_edit_scores.tsv.gz", sep="\t", index=False)
    new = primary.loc[primary.role.eq("new_candidate")]
    assert len(new) == 24
    new.to_csv(r / "outputs/new4_primary_scores.tsv", sep="\t", index=False)
    rows = []
    for key, g in new.groupby("match_key"):
        robust = g.loc[g.legacy_robust]
        fam = {m: direction_set(d, True) for m, d in g.groupby("model")}
        robust_families = {m: s for m, s in fam.items() if s != "no_robust_direction"}
        all_signs = set(robust_families.values())
        state = ("direction_conflict" if "conflict" in all_signs or {"gain", "loss"} <= all_signs else
                 "multifamily_direction_concordant" if len(robust_families) >= 2 else
                 "single_family_direction_support" if robust_families else "scored_without_robust_direction")
        endpoint = {}
        for ep, d in g.groupby("endpoint"):
            endpoint[ep + "_primary_direction"] = direction_set(d)
            endpoint[ep + "_robust_direction"] = direction_set(d, True)
            endpoint[ep + "_robust_outputs"] = int(d.legacy_robust.sum())
        row = dict(variant_key=key, rsid=g.gwfm_ids.iloc[0], ai_status_legacy_rule=state,
                   robust_model_families=len(robust_families), legacy_robust_outputs=len(robust),
                   all_context_stable_outputs=int(g.all_context_sign_stable.sum()),
                   family_directions=";".join(f"{m}:{s}" for m, s in fam.items()), **endpoint)
        for x in g.itertuples():
            prefix = x.model + "_" + x.assay
            for c in ("effect", "reverse_effect", "orientation_sign_agrees", "position_effect_min", "position_effect_max",
                      "position_contexts", "position_robustness_assessed", "position_sign_stable", "all_context_sign_stable"):
                row[prefix + "_" + c] = getattr(x, c)
        rows.append(row)
    review = pd.DataFrame(rows)
    review.to_csv(r / "outputs/new4_direction_robustness.tsv", sep="\t", index=False)
    validation = dict(status="complete_validated", new_candidates=4, sentinels=2, new_primary_scores=24,
                      all_primary_scores=36, all_context_rows=120, frozen_checkpoint_hashes=checkpoints,
                      old_input_and_results_unchanged=True, old_sequence_sentinels_identical=True,
                      sentinel_prediction_regressions=regressions,
                      accessibility_multiple_positions_tested=False, reporter_all_six_context_check_added=True,
                      new_candidate_rank_or_background_pvalues_assigned=False,
                      independent_biological_validation=False,
                      outputs_sha256={p.name: sha(p) for p in (r / "outputs").glob("new4_*.tsv")})
    (r / "metadata/collection_validation.json").write_text(json.dumps(validation, indent=2) + "\n")
    (r / "outputs/COMPLETE.json").write_text(json.dumps({k: v for k, v in validation.items() if k != "sentinel_prediction_regressions"}, indent=2) + "\n")
    print(review[["rsid", "ai_status_legacy_rule", "reporter_primary_direction", "reporter_robust_direction", "accessibility_primary_direction", "accessibility_robust_direction"]].to_string(index=False), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--base", type=Path, default=Path("/__vartfbridge__/work/varTFBridge"))
    main(p.parse_args())
