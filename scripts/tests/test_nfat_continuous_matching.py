import unittest

import numpy as np
import pandas as pd

from run_nfat_continuous_matching import evaluate, fit_weights, pool_for, select


class ContinuousMatchingTests(unittest.TestCase):
    def target(self):
        return dict(chrom='chr21', unit_id='target', maf=.08, gc_fraction=.55,
                    binding=.50, maf_bin=4, gc_bin=5)

    def fixture(self):
        # Symmetric support and 20 chromosomes, each with eight groups.
        rows = []
        for chrom in range(1, 21):
            for j in range(8):
                delta = np.array([1 if j & k else -1 for k in [1, 2, 4]])
                rows.append(dict(control_variant_key=f'{chrom}:{j+1}:T>C', chrom=f'chr{chrom}',
                    unit_id=f'{chrom}_{j}', maf=.08+.005*delta[0], gc_fraction=.55+.01*delta[1],
                    binding=.5+.01*delta[2], maf_bin=4, gc_bin=5,
                    finemap_pip=np.nan if j == 0 else .001,
                    finemap_pip_status='not_assessed_or_unmatched' if j == 0 else 'observed_qc_passed',
                    known_raw_high_pip=False, wide=False, inside_selected_region=j != 0))
        return pool_for(pd.DataFrame(rows), 'FINEMAP', 'U')

    def test_symmetric_weights_and_readiness(self):
        m, w = evaluate(self.fixture(), self.target())
        self.assertTrue(m['solver_ok'])
        self.assertTrue(m['balance_pass'])
        self.assertTrue(m['readiness_pass'])
        self.assertAlmostEqual(w.sum(), 1.)
        self.assertAlmostEqual(m['snp_weight_dispersion_n'], 160.)
        self.assertAlmostEqual(m['chromosome_weight_dispersion_n'], 20.)

    def test_empty_and_unreachable_target_fail_closed(self):
        f = self.fixture()
        m, _ = evaluate(f.iloc[:0], self.target())
        self.assertFalse(m['readiness_pass'])
        f['binding'] = .57
        m, _ = evaluate(f, self.target())
        self.assertFalse(m['solver_ok'])
        self.assertFalse(m['readiness_pass'])

    def test_adjacent_bins_and_continuous_calipers(self):
        f = self.fixture().iloc[:4].copy()
        f.loc[f.index[0], ['maf', 'maf_bin']] = [.11, 5]
        f.loc[f.index[1], ['maf', 'maf_bin']] = [.14, 5]
        f.loc[f.index[2], 'gc_bin'] = 7
        selected = select(f, self.target())
        self.assertIn(f.iloc[0].control_variant_key, set(selected.control_variant_key))
        self.assertNotIn(f.iloc[1].control_variant_key, set(selected.control_variant_key))
        self.assertNotIn(f.iloc[2].control_variant_key, set(selected.control_variant_key))

    def test_chromosome_holdout(self):
        target = dict(self.target(), chrom='chr2', unit_id='2_0')
        f = select(self.fixture(), target)
        self.assertFalse(f.chrom.eq('chr2').any())
        self.assertFalse(f.chrom.eq('chr21').any())

    def test_unknown_and_low_are_disjoint(self):
        f = self.fixture()
        low, unknown = pool_for(f, 'FINEMAP', 'L'), pool_for(f, 'FINEMAP', 'X')
        self.assertFalse(set(low.control_variant_key) & set(unknown.control_variant_key))
        self.assertTrue(unknown.own_pip.isna().all())
        self.assertEqual(len(unknown), 20)
        self.assertEqual(len(low), 140)

    def test_continuous_tilt_and_order_invariance(self):
        f = self.fixture()
        target = dict(self.target(), maf=.081, binding=.502)
        weights, info, _ = fit_weights(f, target)
        self.assertTrue(info['solver_ok'])
        self.assertAlmostEqual(weights @ f.maf, target['maf'], places=7)
        self.assertAlmostEqual(weights @ f.binding, target['binding'], places=7)
        reverse, _, _ = fit_weights(f.iloc[::-1], target)
        np.testing.assert_allclose(weights, reverse[::-1], atol=1e-8)

    def test_raw_counts_cannot_hide_concentrated_weights(self):
        f = self.fixture()
        f['unit_id'] = 'one_group'
        m, _ = evaluate(f, self.target())
        self.assertFalse(m['concentration_pass'])
        self.assertFalse(m['readiness_pass'])


if __name__ == '__main__':
    unittest.main()
