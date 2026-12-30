"""Tests for exhaustive-background matching, counts and non-causal gates."""
import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd

from expand_foodie_site_background import matching_indices, background_gate, normalize_coordinates
from eregulon_calibration_common import tail_summary
from run_motif_perturbation_pilot import score_batch, score_scalar, mutation


class BackgroundTests(unittest.TestCase):
    def test_coordinate_dtype_is_not_a_coordinate_conflict(self):
        a = pd.DataFrame({'hg38_chrom': ['chr1'], 'hg38_pos': [123]})
        b = pd.DataFrame({'hg38_chrom': ['1'], 'hg38_pos': ['123']})
        pd.testing.assert_frame_equal(normalize_coordinates(a), normalize_coordinates(b))

    def test_matching_keeps_more_than_old_caps(self):
        b = np.full(1101, .7)
        h = np.ones(1101, dtype=bool)
        bound, final = matching_indices(b, h, 0, np.arange(1, 1101))
        self.assertEqual(len(bound), 1100)
        self.assertEqual(len(final), 1100)

    def test_cutoff_and_joint_state(self):
        b = np.array([.6, .7, .70000001, .5, .6])
        h = np.array([True, True, True, False, True])
        bound, final = matching_indices(b, h, 0, np.arange(1, 5))
        np.testing.assert_array_equal(bound, [1, 3, 4])
        np.testing.assert_array_equal(final, [1, 4])

    def test_ties_and_missing(self):
        self.assertEqual(tail_summary(.4, [.4, .2])['empirical_tail_rank'], 2 / 3)
        self.assertTrue(np.isnan(tail_summary(.4, [])['empirical_tail_rank']))

    def test_no_promote_sparse_or_unstable(self):
        self.assertFalse(background_gate(99, 'nested_means_within20pct', .001, .2))
        self.assertFalse(background_gate(200, 'unstable', .001, .2))
        self.assertFalse(background_gate(200, 'zero_expectation', .001, .2))
        self.assertFalse(background_gate(np.nan, '', np.nan, np.nan))
        self.assertTrue(background_gate(100, 'nested_means_within20pct', .05, .2))

    def test_scalar_vector_and_canonical_mutation(self):
        rng = np.random.default_rng(20261021)
        counts = rng.uniform(.1, 10, (8, 4))
        pwm = np.log2(counts / counts.sum(axis=1, keepdims=True) / .25)
        seqs = [''.join(rng.choice(list('ACGT'), 101)) for _ in range(9)]
        alts = ['A' if s[50] != 'A' else 'T' for s in seqs]
        expected = np.array([score_scalar(s, a, pwm) for s, a in zip(seqs, alts)])
        np.testing.assert_allclose(score_batch(seqs, alts, pwm), expected, atol=1e-10, rtol=0)
        self.assertEqual(mutation('A', 'G'), mutation('T', 'C'))


if __name__ == '__main__':
    unittest.main()
