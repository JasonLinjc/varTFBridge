"""Small invariant checks before the diagnostic run."""
import unittest
import numpy as np
import pandas as pd

from diagnose_nfat_background_design import DESIGNS, select_design, domain_truncated
from compare_nfat_low_pip_backgrounds import method_masks
from run_nfat_capped_matching import fit_capped
from run_nfat_continuous_matching import select


class DesignChecks(unittest.TestCase):
    def setUp(self):
        self.target = dict(chrom='chr21', unit_id='target', maf=.079791,
                           gc_fraction=.568627, binding=.510324, maf_bin=4, gc_bin=5)
        self.d = pd.DataFrame([dict(self.target, control_variant_key=str(i),
            chrom='chr' + str(i % 20 + 1), unit_id='g' + str(i % 40), wide=False,
            known_low=True, unknown=False, inside_selected_region=False)
            for i in range(120)])

    def test_original_equivalence(self):
        a = select(self.d, self.target)
        b = select_design(self.d, self.target, DESIGNS[0])
        self.assertEqual(set(a.control_variant_key), set(b.control_variant_key))

    def test_relaxations_are_supersets(self):
        base = set(select_design(self.d, self.target, DESIGNS[0]).control_variant_key)
        for design in DESIGNS:
            self.assertTrue(base <= set(select_design(self.d, self.target, design).control_variant_key))

    def test_exclusions(self):
        self.d.loc[0, 'chrom'] = 'chr21'
        self.d.loc[1, 'chrom'] = 'chr22'
        self.d.loc[2, 'unit_id'] = 'target'
        for design in DESIGNS:
            d = select_design(self.d, dict(self.target, chrom='chr22'), design)
            self.assertTrue(not d.chrom.isin(['chr21', 'chr22']).any())
            self.assertTrue(not d.unit_id.eq('target').any())

    def test_caps_and_primary_policy(self):
        for cap in [.01, .015, .02]:
            stats, d = fit_capped(self.d, self.target, cap)
            self.assertTrue(stats['matching_pass'])
            self.assertLessEqual(d.weight.max(), cap + 1e-7)
            self.assertLessEqual(d.groupby('unit_id').weight.sum().max(), .05 + 1e-7)
            self.assertLessEqual(d.groupby('chrom').weight.sum().max(), .1 + 1e-7)
            self.assertAlmostEqual(d.weight.sum(), 1)
            self.assertEqual(stats['primary_readiness_pass'], cap == .01)

    def test_capacity_no_fallback(self):
        stats, d = fit_capped(self.d.iloc[:99], self.target, .01)
        self.assertFalse(stats['matching_pass'])
        self.assertTrue(d.weight.isna().all())

    def test_no_pip_mixing(self):
        d = pd.DataFrame(dict(gctb_PIP=[.001, np.nan, .2, .001],
            gctb_pip_status=['observed_qc_passed', 'not_assessed_or_unmatched',
                             'observed_qc_passed', 'observed_qc_failed'],
            finemap_pip=[np.nan, np.nan, .001, .001],
            finemap_pip_status=['not_assessed_or_unmatched', 'not_assessed_or_unmatched',
                                'observed_qc_passed', 'observed_qc_passed'],
            supplement_robust_low=[False, True, False, False]))
        m = method_masks(d)
        self.assertEqual(m['GWFM'].tolist(), [True, False, False, False])
        self.assertEqual(m['FINEMAP'].tolist(), [False, True, True, True])
        self.assertFalse(m['BOTH'].any())
        self.assertTrue(d.finemap_pip.iloc[:2].isna().all())

    def test_domain_flag(self):
        self.assertFalse(domain_truncated(self.target, DESIGNS[4]))
        self.assertTrue(domain_truncated(dict(self.target, gc_fraction=.69), DESIGNS[4]))

    def test_domain_respects_bin_gate(self):
        pseudo = dict(self.target, maf=.03, maf_bin=3)
        self.assertFalse(domain_truncated(pseudo, DESIGNS[0]))
        self.assertTrue(domain_truncated(pseudo, DESIGNS[1]))


if __name__ == '__main__':
    unittest.main()
