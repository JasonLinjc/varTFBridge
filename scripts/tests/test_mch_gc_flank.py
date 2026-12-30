"""Check motif masking, coordinate orientation and ambiguous-base handling."""
import unittest
import numpy as np
from run_mch_gc_flank_sensitivity import gc_features


class GCFlankTests(unittest.TestCase):
    def test_remove_gc_rich_motif_and_half_integer_center(self):
        seq='A'*95+'G'*10+'A'*96
        result=gc_features([seq],np.array([-.5]),np.array([10])).iloc[0]
        self.assertEqual(result.motif_start_relative,-5)
        self.assertAlmostEqual(result.gc51,10/51)
        self.assertEqual(result.gc51_flank,0)
        self.assertEqual(result.gc51_flank_bases,41)
        self.assertEqual(result.gc201_flank_bases,191)

    def test_partial_motif_overlap_and_ambiguous_outer_window(self):
        seq='N'+'C'*200
        result=gc_features([seq],np.array([-15.]),np.array([41])).iloc[0]
        self.assertEqual(result.motif_start_relative,-35)
        self.assertEqual(result.gc51_flank_bases,20)
        self.assertEqual(result.gc51_flank,1)
        self.assertEqual(result.gc101,1)
        self.assertTrue(np.isnan(result.gc201))
        self.assertTrue(np.isnan(result.gc201_flank))


if __name__=='__main__': unittest.main()
