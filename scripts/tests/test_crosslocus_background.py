import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np

from crosslocus_background_common import blocked_summary, primary_gate


class CrossLocusTests(unittest.TestCase):
    def test_empty_and_ties(self):
        d, _, _ = blocked_summary(.3, [], [], [], 'empty')
        self.assertEqual(d['coverage'], 'no_controls')
        self.assertTrue(np.isnan(d['balanced_tail_fraction']))
        d, _, _ = blocked_summary(.3, [.3, .1], ['a', 'a'], ['1', '1'], 'ties')
        self.assertEqual(d['balanced_tail_fraction'], .5)
        self.assertEqual(d['pooled_tail_rank'], 2 / 3)

    def test_unit_and_chromosome_equal_weights(self):
        d, _, _ = blocked_summary(.5, [.9] * 100 + [.1, .1], ['a'] * 100 + ['b', 'c'],
                                  ['1'] * 101 + ['2'], 'weights')
        self.assertAlmostEqual(d['balanced_tail_fraction'], .25)
        self.assertAlmostEqual(d['balanced_background_mean'], .3)
        self.assertAlmostEqual(d['leave_chrom_tail_max'], .5)
        self.assertAlmostEqual(d['leave_chrom_excess_min'], 0.)

    def test_duplicate_replication_within_unit_does_not_inflate_weight(self):
        a, _, _ = blocked_summary(.5, [.8, .2, .1], ['a', 'a', 'b'], ['1', '1', '2'], 'same')
        b, _, _ = blocked_summary(.5, [.8, .2] * 50 + [.1], ['a'] * 100 + ['b'], ['1'] * 100 + ['2'], 'same')
        for col in ['balanced_tail_fraction', 'balanced_background_mean', 'leave_chrom_tail_max']:
            self.assertAlmostEqual(a[col], b[col])

    def test_bootstrap_reproducible(self):
        args = (.5, np.arange(10) / 10, [f'u{x}' for x in range(10)], [str(x + 1) for x in range(10)], 'fixed')
        a, _, _ = blocked_summary(*args)
        b, _, _ = blocked_summary(*args)
        self.assertEqual(a['bootstrap_tail_high'], b['bootstrap_tail_high'])
        self.assertLessEqual(a['bootstrap_tail_low'], a['bootstrap_tail_high'])

    def test_no_independence_from_large_snp_count(self):
        d, _, _ = blocked_summary(.9, [.1] * 10000, ['same'] * 10000, ['1'] * 10000, 'linked')
        self.assertFalse(primary_gate(d))
        self.assertEqual(d['n_units'], 1)
        self.assertEqual(d['n_chromosomes'], 1)


if __name__ == '__main__':
    unittest.main()
