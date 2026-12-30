#!/usr/bin/env python3
"""Small synthetic checks for all-QC preparation, without restricted data."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from prepare_mch_allqc_enrichment import (
    COMMON_FLAGS, GCTB_FLAGS, ProgramIndex, classify, merged, overlap_mask,
)


def row(**kwargs):
    return {
        "variant_key": "1:101:A>G", "locus_id": "ordinary",
        "reference_status": "reference_validated_normalized", "oversized": "False",
        "gctb_match_status": "exact_hg38_allele_pair",
        "finemap_pip": "0", "gctb_PIP": "0.000001",
        **{k: "False" for k in (*COMMON_FLAGS, *GCTB_FLAGS)}, **kwargs,
    }


class PreparationTests(unittest.TestCase):
    def test_no_pip_threshold_and_missing_not_zero(self):
        frame = pd.DataFrame([row(), row(finemap_pip="", gctb_PIP="0"),
                              row(finemap_pip="nan"), row(finemap_pip="1.1")])
        result = classify(frame, set())
        f, g = result["FINEMAP"], result["GCTB"]
        self.assertEqual(f["state"].tolist(), ["zero", "missing", "missing", "invalid"])
        self.assertEqual(f["eligible"].tolist(), [True, False, False, False])
        self.assertEqual(f["eligible_pip"].iloc[0], 0)
        self.assertTrue(f["eligible_pip"].iloc[1:].isna().all())
        self.assertTrue(g["eligible"].all())
        self.assertEqual(g["eligible_pip"].iloc[0], .000001)

    def test_qc_separate_and_reasons_nonexclusive(self):
        result = classify(pd.DataFrame([
            row(locus_id="saturated"), row(gctb_rhat_flag="True", gctb_skeptical="True"),
            row(low_ld_mac_lt20="True"), row(oversized="True"),
        ]), {"saturated"})
        self.assertEqual(result["FINEMAP"]["eligible"].tolist(), [False, True, False, True])
        self.assertEqual(result["GCTB"]["eligible"].tolist(), [True, False, False, True])
        self.assertIn("gctb_rhat_flag", result["GCTB"]["reasons"].iloc[1])
        self.assertIn("gctb_skeptical", result["GCTB"]["reasons"].iloc[1])
        self.assertTrue(np.isnan(result["GCTB"]["eligible_pip"].iloc[1]))

    def test_invalid_boolean_fails(self):
        with self.assertRaises(ValueError):
            classify(pd.DataFrame([row(gctb_rhat_flag="")]), set())

    def test_half_open_and_indel_overlap(self):
        intervals = merged([(10, 20), (15, 21), (30, 35)])
        actual = overlap_mask(intervals, np.array([9, 10, 20, 21, 35, 8]),
                              np.array([10, 11, 21, 22, 36, 12]))
        self.assertEqual(actual.tolist(), [False, True, True, False, False, True])

    def test_program_deduplication_and_nested_intervals(self):
        index = ProgramIndex(pd.DataFrame([
            {"chrom": "chr1", "start": a, "end": b, "cell": "K562",
             "human_program_id": p}
            for a, b, p in [(0, 100, "A"), (10, 20, "A"), (15, 30, "B")]
        ]))
        self.assertEqual(index.query("chr1", 16, 17), {("K562", "A"), ("K562", "B")})
        self.assertEqual(index.query("chr1", 50, 51), {("K562", "A")})
        self.assertEqual(index.query("chr1", 100, 101), set())
        self.assertFalse(index.candidates("chr2", np.array([1]), np.array([2]))[0])


if __name__ == "__main__":
    unittest.main()
