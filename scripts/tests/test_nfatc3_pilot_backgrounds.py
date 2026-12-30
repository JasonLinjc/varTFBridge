import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from inspect_nfatc3_pilot_backgrounds import measure, deletion_checks, ld_bound


class PilotBackgroundTests(unittest.TestCase):
    def fixture(self):
        return pd.DataFrame(dict(
            chrom=['chr1', 'chr1', 'chr1', 'chr2'],
            unit_id=['a', 'a', 'b', 'c'], unit_r2_02=['a', 'a', 'b', 'c'],
            control_variant_key=['1:10:A>C', '1:20:A>C', '1:1000010:A>C', '2:10:A>C'],
            binding=[.49, .49, .53, .51], gc_fraction=[.5]*4, maf=[.07]*4,
            own_pip=[0, .005, .002, np.nan],
            own_pip_status=['observed_qc_passed']*3 + ['not_assessed_or_unmatched'],
            known_low=[True]*3 + [False], unknown=[False]*3 + [True],
            bad_pip=[False]*4, high=[False]*4, wide=[False]*4,
            inside_selected_region=[True]*3 + [False]))

    def test_group_then_chromosome_mean_and_missing_pip(self):
        f = self.fixture()
        m = measure(f, dict(binding=.5, gc_fraction=.5, maf=.07, maf_width=.05))
        self.assertAlmostEqual(m['binding']['signed'], .01)
        self.assertEqual(m['known_low'], 3)
        self.assertEqual(m['unknown'], 1)
        self.assertEqual(m['intermediate_qc_pass'], 0)
        self.assertTrue(m['balance'])
        self.assertFalse(m['design_gate'])
        self.assertTrue(np.isnan(f.own_pip.iloc[3]))

    def test_empty_view(self):
        m = measure(self.fixture().iloc[:0], {})
        self.assertEqual(m['n'], 0)
        self.assertFalse(m['balance'])

    def test_deletion_recomputes_groups(self):
        m = deletion_checks(self.fixture(), dict(binding=.5, gc_fraction=.5, maf=.07, maf_width=.05), 'unit_id')
        self.assertEqual(m['total'], 3)
        self.assertEqual(m['min_n'], 2)
        self.assertEqual(m['min_groups'], 2)

    def test_seed_pair_bound_counts_unique_seeds(self):
        with patch('inspect_nfatc3_pilot_backgrounds.np.load', return_value=np.array([[1, .02], [.02, 1]])):
            m = ld_bound(self.fixture(), 'unit_id')
        self.assertEqual(m['represented_cross_group_seed_pairs'], 1)
        self.assertAlmostEqual(m['max_seed_pair_r2_upper_bound'], .02)


if __name__ == '__main__':
    unittest.main()
