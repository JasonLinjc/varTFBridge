import unittest
import numpy as np
import pandas as pd
from review_p1_calibration_readiness import weights, classify


class ReadinessTests(unittest.TestCase):
    def test_equal_chromosome_group_weight(self):
        d = pd.DataFrame(dict(chrom=['chr1'] * 4 + ['chr2'], unit_id=['a', 'a', 'a', 'b', 'c']))
        np.testing.assert_allclose(weights(d), [1/12, 1/12, 1/12, 1/4, 1/2])

    def test_categories(self):
        good = dict(n_controls=40, n_units=30, n_chromosomes=15, balance_pass=True,
                    max_unit_share=.05, max_chrom_share=.2)
        clean = dict(n_controls=22, n_units=18, n_chromosomes=10, balance_pass=True)
        self.assertEqual(classify(good, clean, good)[0], 'A_design_priority')
        self.assertEqual(classify(good, dict(clean, balance_pass=False), good)[0], 'B_conditional_design')
        self.assertEqual(classify(dict(good, balance_pass=False), clean, good)[0], 'C_background_improvement')
        self.assertEqual(classify(good, dict(clean, n_controls=0), good)[0], 'C_background_improvement')


if __name__ == '__main__':
    unittest.main()
