import io
import json
from contextlib import redirect_stdout
from pathlib import Path
import tempfile
import unittest

import pandas as pd

from audit_hg19 import main


class AuditTests(unittest.TestCase):
    def test_allele_flip_skeptical_and_unconverged(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for directory in ['results', 'references/hg19', 'imputed']:
                (root / directory).mkdir(parents=True)
            def save(data, path):
                pd.DataFrame(data).to_csv(root / path, sep='\t', index=False)
            save(dict(Index=[1,2], Name=['rs1','rs2'], Chrom=[1,1], Position=[100,200],
                      A1=['G','C'], A2=['A','T'], A1Frq=[.7,.2], A1Effect=[-.02,0],
                      SE=[.01,0], VarExplained=[.001,0], PIP=[.99,0], GelmanRubin_R=[1.3,0]),
                 'results/MCH_hg19.snpRes')
            save(dict(Index=[0,1], ID=['rs1','rs2'], Chrom=[1,1], PhysPos=[100,200],
                      A1=['A','C'], A2=['G','T'], A1Freq=[.3,.2], Block=[1,1]),
                 'references/hg19/snp.info')
            save(dict(SNP=['rs1','rs2'], A1=['A','C'], A2=['G','T'], freq=[.3,.2],
                      b=[.03,.001], se=[.001,.01], p=[1e-10,.8], N=[10000,10000]),
                 'imputed/MCH.imputed.ma')
            (root / 'results/MCH_hg19.skepticalSNPs').write_text('1\trs2\n')
            for suffix in ['parRes','parSetRes']:
                save(dict(Parameter=['hsq'], Mean=[.5], SD=[.01], GelmanRubin_R=[1.02]),
                     'results/MCH_hg19.' + suffix)
            save(dict(CS=[1], Size=[1], SNP=['rs1'], NumUnconvgSNPs=[1]),
                 'results/MCH_hg19.lcs')
            output = io.StringIO()
            with redirect_stdout(output):
                main(root)
            result = json.loads(output.getvalue())
            self.assertEqual(result['counts']['reference_allele_pair_mismatch'], 0)
            self.assertEqual(result['counts']['reference_frequency_difference_gt_1e_5'], 0)
            self.assertEqual(result['counts']['skeptical_found'], 1)
            self.assertEqual(result['counts']['pip_ge_0.9_rhat_gt_1_2'], 1)
            self.assertEqual(result['effects']['high_pip_sign_agreement'], 1)
            self.assertEqual(result['credible_sets']['sets_with_unconverged_snps'], 1)


if __name__ == '__main__':
    unittest.main()
