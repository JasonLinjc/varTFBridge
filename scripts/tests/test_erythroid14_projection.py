"""Regression tests for the fourteen-trait extension; no HPC inputs required."""

from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build_bulk_foodie_network import strong_genetics
from project_foodie_three_cell_finemapping import ERYTHROID_TRAITS, probability, qc


class ExtendedProjectionTests(unittest.TestCase):
    def test_scope(self):
        self.assertEqual(len(ERYTHROID_TRAITS), 14)
        self.assertEqual(len(set(ERYTHROID_TRAITS)), 14)

    def test_qc_methods_are_separate(self):
        row = dict(low_ld_mac_lt20="False", locus_id="L", gctb_match_status="exact_hg38_allele_pair")
        row.update({c: "False" for c in (
            "gctb_rhat_flag", "gctb_rhat_missing_or_nonfinite", "gctb_pip_invalid",
            "gctb_skeptical", "cross_reference_af_difference_gt01",
        )})
        self.assertEqual(qc(row, {"L"}), {"FINEMAP": False, "GCTB": True})
        row["gctb_rhat_missing_or_nonfinite"] = "True"
        self.assertEqual(qc(row, set()), {"FINEMAP": True, "GCTB": False})
        row["low_ld_mac_lt20"] = "True"
        self.assertEqual(qc(row, set()), {"FINEMAP": False, "GCTB": False})

    def test_missing_and_cross_trait_support(self):
        self.assertIsNone(probability(""))
        self.assertEqual(probability("0"), 0)
        a = [.6, np.nan]
        b = [np.nan, .6]
        self.assertFalse(any(strong_genetics(f, g) for f, g in zip(a, b)))


if __name__ == "__main__":
    unittest.main()
