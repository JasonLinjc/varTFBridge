import unittest
import numpy as np
import pandas as pd
from rescreen_foodie_candidate_chains import evidence_tier, method_discrepancy, crispr_status, HELD_KEY


class RescreenTests(unittest.TestCase):
    def setUp(self):
        self.row = dict(variant_key='1:100:A>G', expressed_both_reps=True,
            motif_screen_pass=True, method_discrepancy_any=False,
            ai_status='multifamily_direction_concordant',
            priority='P1_strong_genetic_motif_expression',
            dual_method_strong_any=True, cell='K562', selected_motif_reference_supported=True)

    def test_preserve_pilot(self):
        self.assertTrue(evidence_tier(dict(self.row, variant_key=HELD_KEY)).startswith('H_'))

    def test_evidence_and_cell_gates(self):
        self.assertTrue(evidence_tier(self.row).startswith('A_'))
        self.assertTrue(evidence_tier(dict(self.row, cell='HepG2')).startswith('B_'))
        self.assertTrue(evidence_tier(dict(self.row, ai_status='not_scored_in_this_cell')).startswith('B_'))
        self.assertTrue(evidence_tier(dict(self.row, method_discrepancy_any=True)).startswith('E_'))
        self.assertTrue(evidence_tier(dict(self.row, ai_status='direction_conflict')).startswith('E_'))
        self.assertTrue(evidence_tier(dict(self.row, expressed_both_reps=False)).startswith('Z_'))

    def test_missing_not_zero(self):
        f, g = pd.Series([np.nan, .001, .5, .01]), pd.Series([1., .8, .6, .9])
        self.assertEqual(method_discrepancy(f, g).tolist(), [False, True, False, False])

    def test_crispr_contradiction_and_absence(self):
        d = pd.DataFrame(dict(ValidConnection=[True, True], Regulated=[True, False],
                              PowerAtEffectSize20=[np.nan, .9]))
        self.assertEqual(crispr_status(d)[0], 'positive_and_powered_negative')
        self.assertEqual(crispr_status(d.iloc[:0])[0], 'not_tested')


if __name__ == '__main__':
    unittest.main()
