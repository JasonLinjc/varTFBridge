#!/usr/bin/env python3
"""Independent sequence, effect arithmetic, context completeness and robustness audit."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda: f.read(2**20), b""):
            h.update(b)
    return h.hexdigest()


def main(a):
    r = a.run
    done = json.loads((r / "metadata/collection_validation.json").read_text())
    assert done["status"] == "complete_validated"
    m = json.loads((r / "metadata/input_manifest.json").read_text())
    with gzip.open(r / "inputs/sequences.json.gz", "rt") as f:
        seqs = json.load(f)
    fa = Fasta(m["reference"], as_raw=True, sequence_always_upper=True)
    pairs = 0
    for row in seqs:
        chrom, pos, alleles = row["match_key"].split(":")
        ref, alt = alleles.split(">")
        for length, shift, pair in [(2114, 0, row["long"])] + [(200, s, row["short"][str(s)]) for s in (0, -20, 20)]:
            off = length // 2 + shift
            start = int(pos) - 1 - off
            expected = str(fa["chr" + chrom][start:start + length]).upper()
            assert pair["ref"] == expected and expected[off] == ref
            expected_alt = expected[:off] + alt + expected[off + 1:]
            assert pair["alt"] == expected_alt and pair["offset"] == off
            assert hashlib.sha256(expected.encode()).hexdigest() == pair["ref_sha256"]
            assert hashlib.sha256(expected_alt.encode()).hexdigest() == pair["alt_sha256"]
            pairs += 1
    fa.close()
    all_scores = pd.read_csv(r / "outputs/all_model_contexts.tsv.gz", sep="\t")
    primary = pd.read_csv(r / "outputs/primary_edit_scores.tsv.gz", sep="\t")
    assert len(all_scores) == 120 and len(primary) == 36
    for row in primary.itertuples():
        g = all_scores.loc[all_scores.edit_id.eq(row.edit_id) & all_scores.model.eq(row.model) & all_scores.assay.eq(row.assay)]
        assert len(g) == (6 if row.endpoint == "reporter" else 2)
        forward = g.loc[g["shift"].eq(0) & g.orientation.eq("forward")].iloc[0]
        reverse = g.loc[g["shift"].eq(0) & g.orientation.eq("reverse")].iloc[0]
        expected = forward.alt_prediction - forward.ref_prediction if row.endpoint == "reporter" else np.log2((forward.alt_prediction + 1) / (forward.ref_prediction + 1))
        np.testing.assert_allclose(row.effect, expected, rtol=1e-10, atol=1e-10)
        np.testing.assert_allclose(row.reverse_effect, reverse.effect, rtol=0, atol=0)
        assert bool(row.orientation_sign_agrees) == bool(np.sign(forward.effect) == np.sign(reverse.effect))
        f = g.loc[g.orientation.eq("forward")]
        stable = bool((f.effect > 0).all() or (f.effect < 0).all())
        all_stable = bool((g.effect > 0).all() or (g.effect < 0).all())
        assert bool(row.position_sign_stable) == stable
        assert bool(row.all_context_sign_stable) == all_stable
        assert bool(row.position_robustness_assessed) == (row.endpoint == "reporter")
    for p, digest in m["old_results_sha256"].items():
        assert sha(p) == digest
    summary = dict(status="passed", candidates=4, sentinels=2, sequence_pairs_independently_checked=pairs,
                   primary_rows_checked=36, full_context_rows=120, native_effect_arithmetic=True,
                   position_and_orientation_flags_independently_recomputed=True,
                   original_results_SHA256_unchanged=True, no_cross_model_effect_scaling=True,
                   sentinel_regressions_passed=len(done["sentinel_prediction_regressions"]),
                   interpretation="Software/input reproducibility; not biological validation or calibrated effect significance")
    (r / "metadata/independent_audit.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True)
    main(p.parse_args())
