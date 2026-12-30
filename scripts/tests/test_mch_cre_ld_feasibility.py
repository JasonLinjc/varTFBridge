"""Boundary, missingness and grouping checks for the feasibility pilot."""
import sys
from pathlib import Path
import unittest
import tempfile
from unittest.mock import patch
import pandas as pd
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from assess_mch_cre_ld_feasibility import variants_in_intervals, method_units, candidate_matrix
import assess_mch_cre_ld_feasibility as runner


class FeasibilityTests(unittest.TestCase):
    def test_any_transcript_coding_boundary(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'tiny.gtf'
            path.write_text('chr1\tx\tCDS\t11\t20\t.\t+\t0\tgene_id "g";\n'
                            'chr1\tx\tUTR\t21\t30\t.\t+\t.\tgene_id "g";\n')
            data=pd.DataFrame(dict(hg38_chrom=['1']*4,hg38_pos=[10,11,20,21]))
            with patch.object(runner,'GTF',path):
                self.assertEqual(runner.coding_mask(data).tolist(),[False,True,True,False])

    def test_bed_boundaries_and_overlapping_cre_membership(self):
        intervals=pd.DataFrame([
            dict(unit_id='a',chrom='chr1',start=10,end=20),
            dict(unit_id='b',chrom='chr1',start=15,end=25)])
        data=pd.DataFrame(dict(hg38_chrom=['1']*4,hg38_pos=[10,11,20,21]))
        result=variants_in_intervals(intervals,data)
        self.assertEqual(result,{'a':{1,2},'b':{2,3}})

    def test_qc_missing_is_excluded_zero_is_retained_and_multild_flagged(self):
        inventory=pd.DataFrame([
            dict(unit_id='a',canonical_fraction=1),dict(unit_id='b',canonical_fraction=1)])
        data=pd.DataFrame({'FINEMAP_qc_eligible':[True,False,True],
            'FINEMAP_eligible_pip':[0.,np.nan,.7], 'maf':[.1,.1,.1],
            'locus_unit_r2_0.1':['u1','u1','u2']})
        table,sets,weights,ambiguous=method_units(inventory,{'a':{0,1},'b':{0,2}},
                                                {},data,'FINEMAP','0.1','CRE')
        self.assertEqual(sets,{'a':{0}})
        self.assertEqual(weights,{'a':0.})
        self.assertEqual(ambiguous,1)
        self.assertEqual(table.coverage.iloc[0],.5)

    def test_promoter_and_caliper_boundaries(self):
        table=pd.DataFrame(dict(length=[500,1000,1001,500],n_snps=[2]*4,
            n_genes=[1]*4,n_fp=[1]*4,gc=[.5,.55,.5,.5],maf=[.1]*4,
            coverage=[1.]*4,promoter=[False,False,False,True]))
        matches,_,_,_=candidate_matrix(table,'CRE','structural')
        self.assertEqual(matches[0].tolist(),[0,1])


if __name__=='__main__':
    unittest.main()
