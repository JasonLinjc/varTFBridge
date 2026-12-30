"""Small boundary and direction tests for the descriptive bulk network."""
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build_bulk_foodie_network import ai_summary, spatial_match, strong_genetics, tier
from run_motif_perturbation_pilot import reverse_complement, score_batch, score_scalar


class BulkNetworkTests(unittest.TestCase):
    def test_genetic_boundaries(self):
        self.assertTrue(strong_genetics(.9, np.nan))
        self.assertTrue(strong_genetics(.5, .5))
        self.assertFalse(strong_genetics(.89, .49))
        self.assertFalse(strong_genetics(np.nan, np.nan))
        self.assertTrue(tier(True, True, True).startswith("P1"))
        self.assertTrue(tier(False, True, True).startswith("P2"))
        self.assertTrue(tier(True, True, False).startswith("P3"))

    def test_half_open_geometry(self):
        self.assertTrue(spatial_match(10, 1, 10, 20, 5, 15, 10))
        self.assertFalse(spatial_match(10, 1, 10, 20, 5, 15, 15))
        self.assertFalse(spatial_match(19, 2, 10, 20, 5, 30, 19))

    def test_ai_coverage_and_conflicts(self):
        row = dict(status="ok", interpretation="resolved", orientation_sign_agrees=True,
                   position_sign_stable=True, effect=-1., reverse_effect=-2., model="one")
        self.assertEqual(ai_summary(pd.DataFrame())['ai_status'], "not_scored_in_this_cell")
        d = pd.DataFrame([row, dict(row, model="two")])
        self.assertEqual(ai_summary(d)['ai_status'], "multifamily_direction_concordant")
        d.loc[1, ["effect", "reverse_effect"]] = 1.
        self.assertEqual(ai_summary(d)['ai_status'], "direction_conflict")
        d.loc[1, "model"] = "one"
        self.assertEqual(ai_summary(d)['ai_status'], "direction_conflict")
        d.loc[1, "interpretation"] = "alternative_edit_direction_unresolved"
        self.assertEqual(ai_summary(d)['ai_status'], "single_family_direction_support")
        d.loc[0, "position_sign_stable"] = False
        self.assertEqual(ai_summary(d)['ai_status'], "scored_without_robust_direction")

    def test_scalar_strand_and_allele_symmetry(self):
        rng = np.random.default_rng(901)
        for width in (3, 6, 11):
            pwm = rng.normal(size=(width, 4))
            for _ in range(12):
                seq = ''.join(rng.choice(list('ACGT'), 31))
                alt = next(b for b in 'ACGT' if b != seq[15])
                a = score_batch([seq], [alt], pwm)[0]
                np.testing.assert_allclose(a, score_scalar(seq, alt, pwm), atol=1e-12)
                b = score_batch([reverse_complement(seq)], [reverse_complement(alt)], pwm)[0]
                np.testing.assert_allclose(a[:4], b[:4], atol=1e-12)
                self.assertAlmostEqual(a[4], -b[4])
                swapped = seq[:15] + alt + seq[16:]
                c = score_batch([swapped], [seq[15]], pwm)[0]
                np.testing.assert_allclose(a[:2], c[1::-1], atol=1e-12)
                np.testing.assert_allclose(a[2:4], -c[2:4], atol=1e-12)


if __name__ == '__main__':
    unittest.main()
