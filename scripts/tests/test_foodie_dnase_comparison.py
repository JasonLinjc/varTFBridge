"""Boundary, missingness and selection-bias regression checks."""
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from compare_foodie_dnase import BedIndex, classify, qc_pips
from run_motif_perturbation_pilot import QC_FLAGS
from compare_foodie_dnase_chains import same_trait_strong


class ComparisonTests(unittest.TestCase):
    def test_half_open_union_and_deletion_span(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "a.bed"
            p.write_text("chr1\t10\t20\nchr1\t15\t25\nchr1\t30\t40\n")
            idx = BedIndex(p)
            np.testing.assert_array_equal(idx.overlap("chr1", [9, 10, 24, 25, 29, 40],
                                                     [10, 11, 25, 26, 31, 41]),
                                          [False, True, True, False, True, False])
            self.assertEqual(idx.bp, 25)
            self.assertEqual(idx.bounds("chr1", 24), (10, 25))
            self.assertIsNone(idx.bounds("chr1", 25))

    def test_missing_and_failed_qc_not_zero(self):
        d = pd.DataFrame({
            "reference_status": ["reference_validated_normalized"] * 4,
            "variant_key": ["1:1:A>C", "1:2:A>C", "1:3:A>C", "1:4:A>C"],
            "normalized_duplicate_key": ["False"] * 4,
            "finemap_duplicate_key": ["False"] * 4, "oversized": ["False"] * 4,
            "low_ld_mac_lt20": ["False", "False", "False", "True"],
            "locus_id": ["a", "saturated", "a", "a"],
            "finemap_pip": ["0", "0.9", "", "0.9"],
            "gctb_PIP": ["", "0.8", "0.1", "0.9"],
            "gctb_match_status": ["not_matched_not_zero", "exact_hg38_allele_pair",
                                  "exact_hg38_allele_pair", "exact_hg38_allele_pair"],
            **{f: ["False"] * 4 for f in QC_FLAGS},
        })
        d.loc[2, "gctb_rhat_flag"] = "True"
        common, p = qc_pips(d, {"saturated"})
        self.assertEqual(p["FINEMAP"].iloc[0], 0)
        self.assertTrue(p["FINEMAP"].iloc[1:].isna().all())
        self.assertEqual(p["GCTB"].iloc[1], .8)
        self.assertTrue(p["GCTB"].iloc[[0, 2, 3]].isna().all())
        self.assertFalse(common.iloc[3])

    def test_four_groups_include_non_foodie_candidates(self):
        f = pd.Series([True, True, False, False])
        d = pd.Series([True, False, True, False])
        self.assertEqual(classify(f, d).tolist(), ["both", "FOODIE_only", "DNaseFP_only", "neither"])

    def test_no_cross_trait_pip_maximum_pairing(self):
        g = pd.DataFrame({"FINEMAP_qc_pip": [.6, .01], "GCTB_qc_pip": [.01, .6]})
        self.assertFalse(same_trait_strong(g))
        g.loc[0, "GCTB_qc_pip"] = .5
        self.assertTrue(same_trait_strong(g))


if __name__ == "__main__":
    unittest.main()
