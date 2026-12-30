import unittest
import pandas as pd
from harmonization import orient_reference, recode_effect_alleles
from export_hg38_forward import forward_rows


class HarmonizationTests(unittest.TestCase):
    def fixture(self, a1='T', a2='A', strand='-'):
        old = pd.DataFrame(dict(Chrom=['6'], PhysPos=['105'], A1=[a1], A2=[a2]))
        new = old.copy()
        new.PhysPos = ['796' if strand == '-' else '205']
        chain = {6: [(100,110,1000,200,strand)]}
        return old, new, chain

    def test_reverse_palindrome_and_beta_preservation(self):
        old,new,chain = self.fixture()
        result = orient_reference(old,new,chain)
        self.assertEqual(result.mapping_status.iloc[0], 'resolved')
        self.assertEqual(result.hg38_A1.iloc[0], 'A')
        raw = pd.DataFrame(dict(ALLELE0=['T'], ALLELE1=['A'], BETA=['0.0303072'], A1FREQ=['0.00136874']))
        coded = recode_effect_alleles(raw, result.strand)
        self.assertEqual(coded.ALLELE1.iloc[0], 'T')
        self.assertEqual(coded.BETA.iloc[0], '0.0303072')
        self.assertEqual(coded.A1FREQ.iloc[0], '0.00136874')

    def test_reverse_nonpalindrome_becomes_matchable(self):
        result = orient_reference(*self.fixture('A','C'))
        self.assertEqual((result.hg38_A1.iloc[0],result.hg38_A2.iloc[0]),('T','G'))
        self.assertEqual(result.mapping_status.iloc[0], 'resolved')

    def test_indels_and_ambiguous_chain(self):
        old,new,chain = self.fixture('AT','A')
        self.assertEqual(orient_reference(old,new,chain).mapping_status.iloc[0], 'reverse_indel_requires_normalization')
        old,new,chain = self.fixture('AT','A','+')
        self.assertEqual(orient_reference(old,new,chain).mapping_status.iloc[0], 'resolved')
        old.A1 = ['ATTTTTT']
        self.assertEqual(orient_reference(old,new,chain).mapping_status.iloc[0], 'indel_crosses_chain_gap')
        old,new,chain = self.fixture()
        chain[6] *= 2
        self.assertEqual(orient_reference(old,new,chain).mapping_status.iloc[0], 'unresolved_chain')

    def test_wrong_coordinate_is_not_guessed(self):
        old,new,chain = self.fixture()
        new.PhysPos = ['797']
        self.assertEqual(orient_reference(old,new,chain).mapping_status.iloc[0], 'unresolved_chain')

    def test_export_complements_labels_without_double_flipping_beta(self):
        frame=pd.DataFrame(dict(Name=['rs1','rs2'],A1=['T','AT'],A2=['A','A'],A1Effect=['.03','.1']))
        ledger=pd.DataFrame(dict(ID=['rs1','rs2'],strand=[-1,-1],mapping_status=['resolved','reverse_indel_requires_normalization']))
        result=forward_rows(frame,ledger)
        self.assertEqual(len(result),1)
        self.assertEqual(result.A1.iloc[0],'A')
        self.assertEqual(result.A1Effect.iloc[0],'.03')


if __name__ == '__main__':
    unittest.main()
