"""Regression checks for nullable diagnostic fields in frozen TSV checkpoints."""
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from collect_mch_gc_binding_matched import NULLABLE_NUMERIC, normalize_diagnostics


class CollectionTypesTests(unittest.TestCase):
    def frame(self):
        data = {name: ['', '0', '0.25'] for name in NULLABLE_NUMERIC}
        data.update({name: [False, False, True] for name in (
            'matching_readiness_pass', 'rematched_readiness_pass',
            'joint_bin_histogram_fixed')})
        data['human_program_id'] = ['NA', 'NAN', 'TEST']
        return pd.DataFrame(data)

    def test_empty_stays_missing_and_observed_zero_survives(self):
        original = self.frame()
        result = normalize_diagnostics(original)
        self.assertTrue(np.isnan(result.dominant_locus_share.iloc[0]))
        self.assertEqual(result.dominant_locus_share.iloc[1], 0)
        self.assertEqual(result.dominant_locus_share.le(.5).tolist(), [False, True, True])
        self.assertEqual(result.human_program_id.tolist(), ['NA', 'NAN', 'TEST'])
        self.assertEqual(original.dominant_locus_share.iloc[0], '')

    def test_invalid_numeric_is_not_silently_missing(self):
        frame = self.frame()
        frame.loc[0, 'dominant_locus_share'] = 'bad-value'
        with self.assertRaises(ValueError):
            normalize_diagnostics(frame)

    def test_string_false_is_not_truthy(self):
        frame = self.frame()
        frame['matching_readiness_pass'] = ['False'] * 3
        with self.assertRaises(ValueError):
            normalize_diagnostics(frame)


if __name__ == '__main__':
    unittest.main()
