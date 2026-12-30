import unittest
import numpy as np
import pandas as pd

from score_genomewide_background import counts


class DownstreamTests(unittest.TestCase):
    def test_counts_do_not_impute_pip(self):
        variants = pd.DataFrame(dict(unit_id=['a', 'a', 'b'], chrom=['chr1', 'chr1', 'chr2'], unit_r2_02=['a', 'a', 'b']))
        status = np.array(['not_assessed_or_unmatched', 'observed_qc_passed', 'observed_qc_failed'])
        pip = np.array([np.nan, 0., .5])
        result = counts(np.array([0, 1, 2]), variants, status, pip, np.array([False, False, True]))
        self.assertEqual(result['unknown_pip'], 1)
        self.assertEqual(result['known_low_pip'], 1)
        self.assertEqual(result['unavailable_or_qc_failed'], 1)
        self.assertEqual(result['n_units'], 2)
        self.assertFalse(result['adequate'])
        self.assertTrue(np.isnan(pip[0]))
        self.assertEqual(counts(np.array([], dtype=int), variants, status, pip, np.zeros(3, dtype=bool))['n_controls'], 0)


if __name__ == '__main__':
    unittest.main()
