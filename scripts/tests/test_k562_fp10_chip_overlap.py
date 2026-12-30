"""Small count-based tests for the K562 excess-overlap comparison."""

import unittest

import numpy as np

from scripts.compare_k562_fp10_chip_overlap import jackknife_se, summarize


class ExcessOverlapTests(unittest.TestCase):
    def test_independence_is_one(self):
        result, loo = summarize(np.array([100, 200]), np.array([20, 40]),
                                np.array([50, 100]), np.array([10, 20]))
        self.assertEqual(result["excess_overlap"], 1.0)
        self.assertEqual(result["chip_overlap_percent"], 50.0)
        np.testing.assert_allclose(loo, [1.0, 1.0])
        self.assertEqual(result["jackknife_se"], 0.0)

    def test_full_overlap_is_inverse_chip_frequency(self):
        result, _ = summarize(np.array([100, 100]), np.array([5, 5]),
                              np.array([20, 20]), np.array([5, 5]))
        self.assertEqual(result["excess_overlap"], 5.0)
        self.assertEqual(result["chip_overlap_percent"], 100.0)

    def test_leave_one_out_uses_pooled_counts(self):
        n, a, b, ab = (np.array(x) for x in
                       ([100, 200, 300], [10, 30, 50], [20, 50, 80], [3, 20, 40]))
        result, loo = summarize(n, a, b, ab)
        expected = []
        for index in range(3):
            keep = np.arange(3) != index
            expected.append(ab[keep].sum() * n[keep].sum()
                            / (a[keep].sum() * b[keep].sum()))
        np.testing.assert_allclose(loo, expected)
        self.assertAlmostEqual(result["excess_overlap"], 63 * 600 / (90 * 150))
        self.assertAlmostEqual(result["jackknife_se"], jackknife_se(np.array(expected)))

    def test_invalid_subset_is_rejected(self):
        with self.assertRaises(ValueError):
            summarize(np.array([100, 100]), np.array([10, 10]),
                      np.array([20, 20]), np.array([11, 5]))

    def test_paired_identical_estimates_have_zero_se(self):
        estimates = np.array([7.1, 7.2, 7.0])
        self.assertEqual(jackknife_se(estimates - estimates), 0.0)


if __name__ == "__main__":
    unittest.main()
