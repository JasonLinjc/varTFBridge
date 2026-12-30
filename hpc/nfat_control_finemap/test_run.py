"""Small deterministic tests; production data remain on the HPC."""
import unittest

import pandas as pd

from run import assess_fit, key, parse_log, regions


LOG = '''converged after 1500 iterations
- Log10-BF of >= one causal SNP : -2
- Post-Pr(# of causal SNPs is k) :
  (0 -> 0)
   1 -> 1
   10 -> 0
'''


class Tests(unittest.TestCase):
    def test_merged_windows(self):
        d = pd.DataFrame({'chromosome': [1, 1, 2], 'position': [100, 180, 100]})
        self.assertEqual(regions(d, 50), [[1, 50, 230], [2, 50, 150]])

    def test_allele_key(self):
        self.assertEqual(key(1, 100, 'A', 'G'), key(1, 100, 'G', 'A'))
        self.assertNotEqual(key(1, 100, 'A', 'G'), key(1, 100, 'T', 'C'))

    def test_null_posterior(self):
        self.assertAlmostEqual(parse_log(LOG)['posterior_null_prior_half'], 100 / 101)

    def test_no_convergence(self):
        self.assertFalse(parse_log(LOG.replace('converged after', 'stopped after'))['converged'])

    def test_missing_log_fields_fail(self):
        with self.assertRaises(ValueError):
            parse_log('')

    def fixture(self):
        return (pd.DataFrame({'rsid': ['a', 'b'], 'prob': [.9, .1]}),
                pd.DataFrame({'rsid': ['b', 'a'], 'position': [250000, 500000]}))

    def test_order_independent(self):
        f, s = self.fixture()
        self.assertTrue(assess_fit(f, s, LOG, 1, 1000000)['pass'])

    def test_boundary(self):
        f, s = self.fixture()
        s.loc[s.rsid.eq('a'), 'position'] = 100
        self.assertFalse(assess_fit(f, s, LOG, 1, 1000000)['pass'])

    def test_saturation(self):
        f, s = self.fixture()
        self.assertTrue(assess_fit(f, s, LOG.replace('10 -> 0', '10 -> 0.1'), 1, 1000000)['saturated'])

    def test_missing_pip_fail(self):
        f, s = self.fixture()
        f.loc[0, 'prob'] = float('nan')
        with self.assertRaises(AssertionError):
            assess_fit(f, s, LOG, 1, 1000000)

    def test_duplicate_fail(self):
        f, s = self.fixture()
        f.loc[1, 'rsid'] = 'a'
        with self.assertRaises(AssertionError):
            assess_fit(f, s, LOG, 1, 1000000)


if __name__ == '__main__':
    unittest.main()
