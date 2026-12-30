import unittest

import numpy as np
import pandas as pd

from compare_nfat_low_pip_backgrounds import method_masks, cohort, matching_pool, assert_same_pips
from run_nfat_capped_matching import fit_capped


class Tests(unittest.TestCase):
    def test_csv_roundtrip_allowed(self):
        assert_same_pips(pd.Series([1e-20, np.nan]), pd.Series([np.nextafter(1e-20, 1.), np.nan]))

    def test_threshold_crossing_not_allowed(self):
        with self.assertRaises(AssertionError):
            assert_same_pips(pd.Series([.01]), pd.Series([np.nextafter(.01, 0.)]))

    def test_zero_or_missing_not_filled(self):
        for right in [0., 1e-20]:
            with self.assertRaises(AssertionError):
                assert_same_pips(pd.Series([np.nan]), pd.Series([right]))

    def frame(self):
        return pd.DataFrame(dict(
            gctb_PIP=[.001, .9, .002, np.nan, .01, 0.],
            gctb_pip_status=['observed_qc_passed'] * 3 + ['not_assessed_or_unmatched'] + ['observed_qc_passed'] * 2,
            finemap_pip=[.9, .001, .003, .004, .001, np.nan],
            finemap_pip_status=['observed_qc_passed'] * 5 + ['not_assessed_or_unmatched'],
            known_raw_high_pip=[True, True, False, False, False, False]))

    def test_own_method_independence(self):
        m = method_masks(self.frame())
        self.assertTrue(m['GWFM'][0])
        self.assertTrue(m['FINEMAP'][1])

    def test_common_intersection(self):
        m = method_masks(self.frame())
        self.assertEqual(list(np.flatnonzero(m['BOTH'])), [2])

    def test_unknown_not_zero(self):
        m = method_masks(self.frame())
        self.assertFalse(m['GWFM'][3])
        self.assertFalse(m['FINEMAP'][5])

    def test_threshold(self):
        m = method_masks(self.frame())
        self.assertFalse(m['GWFM'][4])
        self.assertTrue(m['GWFM'][5])

    def test_failed_qc_excluded(self):
        f = self.frame()
        f.loc[2, 'gctb_pip_status'] = 'observed_qc_failed'
        self.assertFalse(method_masks(f)['BOTH'][2])

    def test_supplement_does_not_impute(self):
        f = self.frame()
        f['supplement_robust_low'] = [False] * 5 + [True]
        self.assertTrue(method_masks(f)['FINEMAP'][5])
        self.assertTrue(pd.isna(f.loc[5, 'finemap_pip']))

    def test_insufficient_capacity_no_weights(self):
        f = pd.DataFrame(dict(control_variant_key=['x'], chrom=['chr1'], unit_id=['u']))
        f = matching_pool(f, pd.Series([True]))
        stats, weighted = fit_capped(f, {})
        self.assertFalse(stats['primary_readiness_pass'])
        self.assertTrue(weighted.weight.isna().all())

    def test_cohort_pip_blind(self):
        f = pd.DataFrame(dict(control_variant_key=['a', 'b'], chrom=['chr1', 'chr2'],
            unit_id=['u1', 'u2'], wide=[False, False], maf=[.08, .08],
            gc_fraction=[.5, .5], binding=[.5, .5], maf_bin=[4, 4], gc_bin=[5, 5]))
        t = dict(chrom='chr21', unit_id='target', maf=.08, gc_fraction=.5,
                 binding=.5, maf_bin=4, gc_bin=5)
        a = cohort(f, t).control_variant_key.tolist()
        f['gctb_PIP'] = [.9, 0.]
        self.assertEqual(a, cohort(f, t).control_variant_key.tolist())


if __name__ == '__main__':
    unittest.main()
