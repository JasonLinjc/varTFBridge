import unittest
import pandas as pd

from prepare import validate_raw, variant_keys


class PreparationTests(unittest.TestCase):
    def setUp(self):
        self.row = dict(CHROM='6', GENPOS='30000000', ID='source1',
                        ALLELE0='A', ALLELE1='T', A1FREQ='0.0013', INFO='0.8',
                        N='469409', TEST='ADD', BETA='-1.1497', SE='0.0252008',
                        p_regenie='0', LOG10P='453.713')

    def test_retains_palindromic_low_frequency_low_info_mhc_and_zero_p(self):
        frame = pd.DataFrame([self.row])
        self.assertTrue(validate_raw(frame).iloc[0])
        self.assertEqual(frame.N.iloc[0], '469409')
        self.assertEqual(frame.BETA.iloc[0], '-1.1497')

    def test_retains_literal_indels(self):
        self.assertTrue(validate_raw(pd.DataFrame([dict(self.row, ALLELE0='CA', ALLELE1='C')])).iloc[0])

    def test_rejects_invalid_statistics(self):
        for patch in [dict(SE='0'), dict(N='-1'), dict(BETA='nan'), dict(CHROM='X'), dict(TEST='DOM')]:
            self.assertFalse(validate_raw(pd.DataFrame([dict(self.row, **patch)])).iloc[0])

    def test_mapping_keeps_positions_and_is_allele_order_invariant(self):
        frame = pd.DataFrame([self.row])
        a = variant_keys(frame.CHROM, frame.GENPOS, frame.ALLELE0, frame.ALLELE1)
        b = variant_keys(frame.CHROM, frame.GENPOS, frame.ALLELE1, frame.ALLELE0)
        self.assertEqual(a.iloc[0], '6:30000000:A:T')
        self.assertEqual(a.iloc[0], b.iloc[0])


if __name__ == '__main__':
    unittest.main()
