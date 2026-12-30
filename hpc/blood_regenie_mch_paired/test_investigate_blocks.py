import gzip
from pathlib import Path
import struct
import tempfile
import unittest

import numpy as np
import pandas as pd

from investigate_blocks import align
from investigate_strand import ld_screen, segments


class BlockInvestigationTests(unittest.TestCase):
    def test_reverse_chain_coordinates(self):
        chain=b'chain 100 chr6 1000 + 100 110 chr6 1000 - 200 210 1\n10\n'
        segment=segments(gzip.compress(chain))[0]
        chrom,start,end,qsize,qstart,strand=segment
        self.assertEqual((chrom,start,end,strand),(6,100,110,'-'))
        self.assertEqual(qsize-1-(qstart+104-start),795)

    def test_allele_alignment(self):
        frame=pd.DataFrame(dict(A1=['A','G'],A2=['G','A'], A1_imp=['A','A'],
                                A2_imp=['G','G'],b_imp=[.1,.2],freq_imp=[.2,.3]))
        align(frame,'_imp')
        np.testing.assert_allclose(frame.b_aligned_imp,[.1,-.2])
        np.testing.assert_allclose(frame.f_aligned_imp,[.2,.7])
        self.assertTrue(frame.valid_imp.all())

    def test_eigen_layout_and_sign_counterfactual(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            directory=root/'references/hg19'
            directory.mkdir(parents=True)
            values,vectors=np.linalg.eigh([[1,.99],[.99,1]])
            payload=struct.pack('<iiff',2,2,2,1)+values.astype('<f4').tobytes()+vectors.astype('<f4').tobytes(order='F')
            (directory/'block1.eigen.bin').write_bytes(payload)
            frame=pd.DataFrame(dict(ID=['rs1','rs2'],b_aligned=[3.,-3.],se_imp=[1.,1.]))
            result=ld_screen(root,1,frame,pd.Series([False,True]))
            pair=result['selected_ld_pairs'][0]
            self.assertAlmostEqual(pair['r_lowrank'],.99,places=5)
            self.assertEqual(pair['abs_contrast_before'],6)
            self.assertEqual(pair['abs_contrast_after'],0)
            self.assertLess(result['residual_rms_before'],1e-6)


if __name__=='__main__':
    unittest.main()
