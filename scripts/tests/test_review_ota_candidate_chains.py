"""Regression checks for bounded evidence review, not changes to source inference."""

import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from review_ota_candidate_chains import join_programs, representative, review_group, state


class CandidateReviewTests(unittest.TestCase):
    def test_programs_not_counted_twice_across_components(self):
        self.assertEqual(join_programs(["P28;P40", "P40", "", "P3"]), "P3;P28;P40")

    def test_missing_is_not_negative_and_p_is_not_q(self):
        self.assertEqual(state(False, np.nan, np.nan), "unmeasured_or_unavailable")
        self.assertEqual(state(True, .000746, .0942), "nominal_only_not_BH")
        self.assertEqual(state(True, .08, .7), "measured_not_nominally_significant")
        self.assertEqual(state(True, .001, .03), "BH_supported")
        self.assertEqual(state(True, 0., 0., True), "self_knockdown_excluded")

    def test_motif_gap_not_promoted_by_AI(self):
        self.assertEqual(review_group("P3", True), "pair_supported_motif_or_expression_gap")
        self.assertEqual(review_group("P2", False), "pair_supported_AI_uncertain")
        self.assertEqual(review_group("P2", True), "pair_supported_AI_concordant")

    def test_trait_pips_are_from_same_row_and_missing_kept(self):
        frame = pd.DataFrame([
            dict(cell="K562", variant_key="v", oversized="False", trait="MCH", ordinary_finemap_eligible_pip="1",
                 ordinary_gctb_eligible_pip="0.4", selected_primary_ordinary="True", gwas_beta_alt=".01", alt="T", locus_id="a"),
            dict(cell="K562", variant_key="v", oversized="False", trait="MCV", ordinary_finemap_eligible_pip=".8",
                 ordinary_gctb_eligible_pip="", selected_primary_ordinary="True", gwas_beta_alt="-.02", alt="T", locus_id="b"),
        ])
        row = representative(frame, "v", "rs144204502")
        self.assertEqual(row["display_trait"], "MCV")
        self.assertEqual(row["finemap_qc_pip"], .8)
        self.assertIsNone(row["gctb_qc_pip"])
        self.assertEqual(row["beta_alt"], -.02)


if __name__ == "__main__":
    unittest.main()
