import sys
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build_motif_ld_units import UnionFind, decode, merge_spans
from calibrate_motif_spatial_null import Axis, shift_scores, upper_p, wilson
from collect_motif_ld_calibration import bh
from review_motif_background import concentration


class LDCalibrationTests(unittest.TestCase):
    def test_bed_decode(self):
        result = decode(bytes([0b11100100]), 4)
        np.testing.assert_allclose(result, [2, np.nan, 1, 0], equal_nan=True)

    def test_span_closure(self):
        frame = pd.DataFrame(dict(locus_id=["a", "b", "c"], start=[0, 20, 40], end=[10, 30, 50]))
        graph = UnionFind(frame.locus_id)
        graph.union("a", "c")
        merge_spans(frame, graph)
        self.assertEqual(len({graph.find(k) for k in frame.locus_id}), 1)

    def test_accessible_axis(self):
        axis = Axis([[10, 20], [30, 40]])
        np.testing.assert_allclose(axis.map([9, 10, 19.5, 20, 30, 39, 40]),
                                   [np.nan, 0, 9.5, np.nan, 10, 19, np.nan], equal_nan=True)
        np.testing.assert_array_equal(axis.track([[15, 35]]), [[5, 15]])
        self.assertEqual(axis.length, 20)

    def test_joint_circular_shift(self):
        axis = Axis([[0, 8]])
        track = axis.track([[0, 2], [6, 8]])
        fractions = np.arange(8)/8
        x, center = np.array([0., 1., 7.]), np.array([.5, 1.5, 6.5])
        weights = np.array([[1, 2], [3, 4], [5, 6]])
        actual = shift_scores(x, center, weights, track, 8, fractions)
        expected = []
        for offset in range(8):
            summed = np.zeros(2)
            for i in range(3):
                a, b = (x[i]-offset) % 8, (center[i]-offset) % 8
                if any(s <= a < e for s, e in track) and any(s <= b < e for s, e in track):
                    summed += weights[i]
            expected.append(summed)
        np.testing.assert_array_equal(actual, expected)
        self.assertTrue(np.all(actual.sum(axis=0) > 0))

    def test_finite_randomization_p_and_ties(self):
        reference = np.array([0, 0, 1, 2])
        np.testing.assert_allclose(upper_p(reference, [0, 1, 3]), [1, .6, .2])
        self.assertEqual(float(upper_p(np.zeros(9999), 0)), 1)

    def test_internal_null_calibration(self):
        rng = np.random.default_rng(17)
        ref, pseudo = rng.normal(size=9999), rng.normal(size=1000)
        rejected = int((upper_p(ref, pseudo) <= .05).sum())
        low, high = wilson(rejected, 1000)
        self.assertLess(high, .075)
        self.assertLess(low, .05)

    def test_dominance_and_zero_denominator(self):
        single = concentration([0, 0, 3, 0])
        self.assertEqual(single["effective_loci"], 1)
        self.assertEqual(single["top1_share"], 1)
        balanced = concentration([1, 1, 1, 1])
        self.assertEqual(balanced["effective_loci"], 4)
        self.assertEqual(balanced["top1_share"], .25)
        self.assertTrue(np.isnan(concentration([0, 0])["top1_share"]))

    def test_bh_preserves_full_family(self):
        np.testing.assert_allclose(bh([.01, .04, 1]), [.03, .06, 1])
        np.testing.assert_allclose(bh([1, 1, 1]), [1, 1, 1])

    def test_shift_preserves_track_coverage(self):
        axis = Axis([[0, 100]])
        track = np.array([[10, 25], [50, 65]])
        x = np.arange(100, dtype=float)
        result = shift_scores(x, x, np.ones((100, 1)), track, axis.length, np.arange(100)/100)
        np.testing.assert_array_equal(result, np.full((100, 1), 30))


if __name__ == "__main__":
    unittest.main()
