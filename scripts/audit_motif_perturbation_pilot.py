#!/usr/bin/env python3
"""Validate descriptive pilot outputs without assigning biological validity."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def main(args):
    comparisons, matching, audit = [], [], {}
    for trait in ("MCH", "MCV", "RBCDW"):
        root = args.root / "results" / trait
        summary = json.loads((root / "summary.json").read_text())
        assert summary["status"] == "complete_descriptive_pilot"
        assert summary["motifs"] == 14 and summary["scalar_checks_per_motif"] == 50
        targets = pd.read_csv(root / "targets.tsv.gz", sep="\t", keep_default_na=False)
        controls = pd.read_csv(root / "candidate_controls.tsv.gz", sep="\t", keep_default_na=False)
        pairs = pd.read_csv(root / "matched_pairs.tsv.gz", sep="\t", keep_default_na=False)
        sequences = pd.read_csv(root / "sequence_qc.tsv.gz", sep="\t", keep_default_na=False)
        assert not targets.duplicated(["method", "variant_key"]).any()
        assert not controls.duplicated(["method", "variant_key"]).any()
        assert not pairs.duplicated(["method", "target", "control"]).any()
        assert targets.pip.between(.1, 1).all()
        assert controls.pip.between(0, .01, inclusive="left").all()
        assert controls.groupby(["method", "stratum"]).size().le(summary.get("candidate_limit", 32)).all()
        assert targets.ref.str.len().eq(1).all() and targets.alt.str.len().eq(1).all()
        assert sequences.variant_key.is_unique
        sequence_index = sequences.set_index("variant_key")
        joined = pairs.merge(
            targets[["method", "variant_key", "stratum", "controls", "locus_id"]],
            left_on=["method", "target"], right_on=["method", "variant_key"],
            validate="many_to_one", suffixes=("", "_target"),
        ).merge(
            controls[["method", "variant_key", "stratum", "locus_id"]],
            left_on=["method", "control"], right_on=["method", "variant_key"],
            validate="many_to_one", suffixes=("", "_control"),
        )
        assert len(joined) == len(pairs)
        assert joined.stratum.eq(joined.stratum_target).all()
        assert joined.stratum.eq(joined.stratum_control).all()
        assert joined.locus_id.eq(joined.locus_id_target).all()
        assert joined.locus_id.eq(joined.locus_id_control).all()
        assert pairs.target.map(sequence_index.gc_bin).eq(
            pairs.control.map(sequence_index.gc_bin)
        ).all()
        assert pairs.control.map(sequence_index.score_status).eq("scored").all()
        assert pairs.target.map(sequence_index.score_status).eq("scored").all()
        pair_counts = pairs.groupby(["method", "target"]).size()
        for row in targets.itertuples():
            assert pair_counts.get((row.method, row.variant_key), 0) == row.controls
            assert 0 <= row.controls <= summary.get("control_limit", 8)
        score_counts = {}
        score_rows = 0
        for chunk in pd.read_csv(root / "allele_scores.tsv.gz", sep="\t", chunksize=100000):
            numeric = chunk.select_dtypes(include="number")
            assert np.isfinite(numeric).all().all()
            np.testing.assert_allclose(chunk.alt_score - chunk.ref_score, chunk.delta_alt_ref, atol=1e-10)
            assert chunk.modulation.abs().le(1 + 1e-10).all()
            assert (chunk.delta_alt_ref * chunk.modulation).ge(-1e-12).all()
            for motif, sub in chunk.groupby("motif_id"):
                keys = score_counts.setdefault(motif, set())
                assert not (keys & set(sub.variant_key)) and sub.variant_key.is_unique
                keys.update(sub.variant_key)
            score_rows += len(chunk)
        assert len(score_counts) == 14
        assert all(len(keys) == summary["scored_unique_variants"] for keys in score_counts.values())
        expected_keys = set(targets.loc[targets.score_status.eq("scored"), "variant_key"]) | set(pairs.control)
        assert all(keys == expected_keys for keys in score_counts.values())
        comparison = pd.read_csv(root / "descriptive_comparison.tsv", sep="\t")
        locus = pd.read_csv(root / "locus_contributions.tsv.gz", sep="\t")
        keys = ["trait", "motif_id", "human_tf_symbols", "method", "cell", "layer"]
        numeric = ["targets", "pip_mass", "overlap_targets", "observed_all", "matched_targets",
                   "matched_pip_mass", "observed_matched", "expected_matched"]
        assert len(comparison) == 14 * 2 * 11
        assert not comparison.duplicated(keys).any()
        assert not locus.duplicated(keys + ["locus_id"]).any()
        grouped = locus.groupby(keys)[numeric].sum().sort_index()
        reported = comparison.set_index(keys).sort_index()
        assert grouped.index.equals(reported.index)
        np.testing.assert_allclose(grouped[numeric], reported[numeric], atol=1e-9)
        assert (locus[numeric] >= -1e-12).all().all()
        assert (locus.observed_all <= locus.pip_mass + 1e-9).all()
        assert (locus.observed_matched <= locus.matched_pip_mass + 1e-9).all()
        assert (locus.expected_matched <= locus.matched_pip_mass + 1e-9).all()
        assert (locus.matched_targets <= locus.targets).all()
        for method, t in targets.groupby("method"):
            matching.append({
                "trait": trait, "method": method, "target_snvs": len(t),
                "scored_targets": int(t.score_status.eq("scored").sum()),
                "matched_ge3": int((t.score_status.eq("scored") & t.controls.ge(3)).sum()),
                "unmatched_lt3": int(t.controls.lt(3).sum()),
                "matched_fraction": float(t.controls.ge(3).mean()),
                "target_pip_mass": float(t.pip.sum()),
                "matched_pip_mass": float(t.loc[t.controls.ge(3), "pip"].sum()),
            })
            for flag in ("oversized", "low_ld_mac_lt20", "normalized_duplicate_key", "finemap_duplicate_key"):
                assert t[flag].eq(False).all()
            if method == "GCTB":
                assert t.gctb_match_status.eq("exact_hg38_allele_pair").all()
        comparisons.append(comparison)
        audit[trait] = {"status": "technical_audit_passed", "scored_rows": score_rows,
                        "target_method_rows": len(targets), "pairs": len(pairs),
                        "comparison_rows": len(comparison), "locus_rows": len(locus)}
    out = args.root / "audit"
    out.mkdir(exist_ok=False)
    pd.concat(comparisons, ignore_index=True).to_csv(out / "descriptive_comparison.tsv", sep="\t", index=False)
    pd.DataFrame(matching).to_csv(out / "matching_summary.tsv", sep="\t", index=False)
    with (out / "audit.json").open("x") as handle:
        json.dump(audit, handle, indent=2)
    print(json.dumps(audit), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    main(parser.parse_args())
