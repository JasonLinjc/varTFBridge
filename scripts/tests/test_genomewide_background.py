"""Small deterministic correctness tests; no reference dataset required."""
import unittest
import numpy as np
import pandas as pd

from genomewide_background_common import decode, interval_blocks, pip_state, strata
from run_motif_perturbation_pilot import score_batch, score_scalar


class GenomewideBackgroundTests(unittest.TestCase):
    def test_missing_pip_not_zero(self):
        values = pd.Series([np.nan, 0., .2, 2., .3, np.nan])
        status = pip_state(values, pd.Series([False, True, True, True, True, True]),
                           pd.Series([False, False, False, False, False, True]),
                           pd.Series([False, True, False, True, True, False]))
        self.assertEqual(status.tolist(), ['not_assessed_or_unmatched', 'observed_qc_passed',
            'observed_qc_failed', 'invalid_pip', 'observed_qc_passed', 'ambiguous_match'])
        self.assertTrue(np.isnan(values[0]))

    def test_ld_interval_closure(self):
        values = np.eye(6)
        values[0, 2] = values[2, 0] = .15
        values[2, 4] = values[4, 2] = .12
        self.assertEqual(interval_blocks(values, .1).tolist(), [0, 0, 0, 0, 0, 1])
        self.assertEqual(interval_blocks(values, .2).tolist(), list(range(6)))

    def test_decode(self):
        np.testing.assert_allclose(decode(bytes([0b11100100]), 4), [2, np.nan, 1, 0])
        np.testing.assert_allclose(decode(bytes([0]), 3), [2, 2, 2])

    def test_strata_orientation(self):
        self.assertEqual(strata([.1, .1], ['A', 'T'], ['G', 'C']), ['5|A>G', '5|A>G'])

    def test_score_agreement(self):
        rng = np.random.default_rng(713)
        pwm = rng.normal(size=(8, 4))
        sequences = [''.join(rng.choice(list('ACGT'), 101)) for _ in range(8)]
        alts = ['C' if s[50] != 'C' else 'A' for s in sequences]
        expected = np.array([score_scalar(s, a, pwm) for s, a in zip(sequences, alts)])
        np.testing.assert_allclose(score_batch(sequences, alts, pwm), expected, atol=1e-10)


if __name__ == '__main__':
    unittest.main()
