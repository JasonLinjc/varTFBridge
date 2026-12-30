import unittest

import numpy as np

from run_nfat_capped_matching import fit_capped
if __package__:
    from . import test_nfat_continuous_matching as continuous_tests
else:
    import test_nfat_continuous_matching as continuous_tests


class CappedMatchingTests(unittest.TestCase):
    def setUp(self):
        helper = continuous_tests.ContinuousMatchingTests()
        self.frame, self.target = helper.fixture(), helper.target()

    def test_primary_caps_and_actual_support(self):
        m, f = fit_capped(self.frame, self.target)
        self.assertTrue(m['primary_readiness_pass'])
        self.assertGreaterEqual(m['support_n'], 100)
        self.assertLessEqual(m['max_snp_mass'], .01 + 1e-7)
        self.assertLessEqual(m['max_group_mass'], .05 + 1e-7)
        self.assertLessEqual(m['max_chromosome_mass'], .1 + 1e-7)
        self.assertAlmostEqual(f.weight.sum(), 1.)
        self.assertGreaterEqual(m['snp_weight_dispersion_n'], 100 - 1e-6)

    def test_capacity_failure_does_not_create_weights(self):
        m, f = fit_capped(self.frame.iloc[:59], self.target)
        self.assertFalse(m['matching_pass'])
        self.assertEqual(m['failure'], 'insufficient_capacity_before_optimization')
        self.assertTrue(f.weight.isna().all())

    def test_covariate_infeasibility_retained(self):
        f = self.frame.copy()
        f['binding'] = .57
        m, weighted = fit_capped(f, self.target)
        self.assertFalse(m['matching_pass'])
        self.assertEqual(m['failure'], 'infeasible_covariate_or_capacity_constraints')
        self.assertTrue(weighted.weight.isna().all())

    def test_design_sensitivity_is_never_primary(self):
        m, _ = fit_capped(self.frame.iloc[:80], self.target, .02)
        self.assertTrue(m['matching_pass'])
        self.assertFalse(m['primary_readiness_pass'])

    def test_order_invariance_and_missing_pip_preservation(self):
        _, a = fit_capped(self.frame, self.target)
        _, b = fit_capped(self.frame.iloc[::-1], self.target)
        np.testing.assert_allclose(a.weight, b.weight, atol=1e-10)
        self.assertTrue(a.loc[a.unknown, 'own_pip'].isna().all())

    def test_chromosome_cap_is_not_only_SNP_cap(self):
        f = self.frame.copy()
        f['chrom'] = 'chr1'
        m, _ = fit_capped(f, self.target)
        self.assertFalse(m['matching_pass'])


if __name__ == '__main__':
    unittest.main()
