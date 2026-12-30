import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from eregulon_calibration_common import bh, merge_intervals, tail_summary
from calibrate_motif_spatial_null import Axis, shift_scores, upper_p, wilson


class ERegulonTests(unittest.TestCase):
    def test_bh_full_family(self):
        np.testing.assert_allclose(bh([.01, .04, 1]), [.03, .06, 1])
        np.testing.assert_allclose(bh([1, .04, .01]), [1, .06, .03])

    def test_background_ties_and_missing(self):
        self.assertTrue(np.isnan(tail_summary(1, [])['empirical_tail_rank']))
        self.assertEqual(tail_summary(1, [0, 1, 2])['empirical_tail_rank'], .75)
        self.assertEqual(tail_summary(3, [0, 1, 2])['empirical_tail_rank'], .25)
        self.assertEqual(tail_summary(0, np.zeros(128))['background_stability'], 'zero_expectation')
        self.assertEqual(tail_summary(1, np.ones(100))['background_status'], 'adequate_count_only')
        self.assertEqual(tail_summary(1, np.ones(19))['background_status'], 'insufficient')

    def test_union_and_half_open_axis(self):
        np.testing.assert_array_equal(merge_intervals([[2,4],[0,2],[8,10]]), [[0,4],[8,10]])
        axis = Axis([[0,4],[8,10]])
        np.testing.assert_allclose(axis.map([0,3.5,4,8,10]), [0,3.5,np.nan,4,np.nan],equal_nan=True)

    def test_joint_shift_and_tie_p(self):
        x=np.array([0.,1.,7.]); weights=np.array([[1.,2.],[3.,4.],[5.,6.]])
        track=np.array([[0,2],[6,8]])
        actual=shift_scores(x,x,weights,track,8,np.arange(8)/8)
        expected=[]
        for offset in range(8):
            hit=[any(a <= ((p-offset)%8) < b for a,b in track) for p in x]
            expected.append(weights[hit].sum(axis=0))
        np.testing.assert_array_equal(actual,expected)
        self.assertEqual(float(upper_p(np.array([0.,0.,1.,2.]),1)),.6)
        self.assertEqual(float(upper_p(np.zeros(9999),0)),1)

    def test_internal_calibration(self):
        rng=np.random.default_rng(17)
        p=upper_p(rng.normal(size=9999),rng.normal(size=1000))
        self.assertLess(wilson(int((p<=.05).sum()),1000)[1],.075)


if __name__=='__main__':
    unittest.main()
