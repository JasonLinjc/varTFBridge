#!/usr/bin/env python3
"""Missing bigWig bases must not turn into quantitative zero signal."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd
import pyBigWig

from assess_mch_dnase_cre_matching import signal_inventory
from assess_mch_cre_ld_feasibility import sha


class TestSignalExtraction(unittest.TestCase):
    def test_exact_mean_and_missing_coverage(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            receipt = []
            for rep, accession in [(1, 'ENCFF413AHU'), (2, 'ENCFF936BDN')]:
                path = root/(accession+'.bigWig')
                bw = pyBigWig.open(str(path), 'w')
                bw.addHeader([('chr1', 248956422)])
                bw.addEntries(['chr1', 'chr1'], [0, 20], ends=[10, 25], values=[2., 4.])
                bw.close()
                receipt.append(dict(accession=accession, path=str(path), sha256=sha(path),
                                    assembly='GRCh38', replicate=[rep]))
            (root/'signal_receipt.json').write_text(json.dumps(dict(files=receipt)))
            inventory = pd.DataFrame(dict(unit_id=['complete', 'missing', 'partial'],
                chrom=['chr1']*3, start=[0, 10, 20], end=[10, 20, 30]))
            result = signal_inventory(inventory, root, root)
            for rep in [1, 2]:
                np.testing.assert_allclose(result[f'dnase_rep{rep}_mean'], [2., np.nan, 4.], equal_nan=True)
                np.testing.assert_allclose(result[f'dnase_rep{rep}_coverage'], [1., 0., .5])
                self.assertTrue(np.isnan(result[f'dnase_rep{rep}_log'].iloc[1]))
            self.assertEqual(result.dnase_eligible.tolist(), [True, False, False])


if __name__ == '__main__':
    unittest.main()
