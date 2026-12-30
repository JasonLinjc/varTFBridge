import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'blood_regenie_mch_paired'))
sys.path.insert(0,str(HERE))
from prepare_mch import align_to_native, in_regions, merge_regions
from collect_mch import finemap_sets


class MCHTests(unittest.TestCase):
    def test_regions_merge_without_truncation_and_cover_all_seeds(self):
        self.assertEqual(merge_regions([(1,1000),(1,1150),(1,5000),(2,1000)],100),
                         [[1,900,1250],[1,4900,5100],[2,900,1100]])
        np.testing.assert_array_equal(in_regions(np.array([899,900,1250,1251]),[(900,1250)]),[False,True,True,False])

    def test_native_allele_swap_changes_beta_and_frequency_once(self):
        raw=pd.DataFrame(dict(ALLELE1=['A','A'],BETA=['.03','-.2'],A1FREQ=['.001','.7']))
        ref=pd.DataFrame(dict(a1=['A','G'],a2=['T','A']))
        beta,freq=align_to_native(raw,ref)
        np.testing.assert_allclose(beta,[.03,.2])
        np.testing.assert_allclose(freq,[.001,.3])

    def test_does_not_guess_complement_in_native_hg38(self):
        raw=pd.DataFrame(dict(ALLELE1=['A'],BETA=['.03'],A1FREQ=['.001']))
        ref=pd.DataFrame(dict(a1=['T'],a2=['C']))
        with self.assertRaises(ValueError): align_to_native(raw,ref)

    def test_finemap_credible_sets_keep_conditional_k(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            (root/'output.cred2').write_text('# Post-Pr(# of causal SNPs is 2) = 0.8\n#log10bf 3 NA 4 NA\nindex cred1 prob1 cred2 prob2\n1 rs1 .9 rs2 .8\n2 rs3 .1 NA NA\n')
            members,records=finemap_sets(root)
            self.assertEqual(members['rs2'],['k2:cred2'])
            self.assertEqual(len(records),3)
            self.assertTrue(all(r['conditional_k']==2 and r['posterior_k']==.8 for r in records))


if __name__=='__main__': unittest.main()
