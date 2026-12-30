import unittest

import numpy as np
import pandas as pd

from integrate_nfat_chain_calibration import method_pool, matched, pseudo_targets, backfill


class NfatIntegrationTests(unittest.TestCase):
    def fixture(self):
        return pd.DataFrame(dict(
            control_variant_key=['1:1:T>C', '1:2:T>C', '2:1:T>C', '3:1:T>C', '21:1:T>C'],
            chrom=['chr1', 'chr1', 'chr2', 'chr3', 'chr21'],
            unit_id=['a', 'a', 'b', 'c', 'd'], binding=[.5, .51, .5, .5, .5],
            finemap_pip=[np.nan, .001, .2, .001, .001],
            finemap_pip_status=['not_assessed_or_unmatched'] + ['observed_qc_passed'] * 4,
            known_raw_high_pip=[False, False, True, False, False],
            wide=[False, False, False, True, False]))

    def test_unknown_never_low(self):
        f = self.fixture()
        u, low = method_pool(f, 'FINEMAP', 'U'), method_pool(f, 'FINEMAP', 'L')
        self.assertIn('1:1:T>C', set(u.control_variant_key))
        self.assertNotIn('1:1:T>C', set(low.control_variant_key))
        self.assertTrue(u.loc[u.unknown, 'own_pip'].isna().all())
        self.assertNotIn('2:1:T>C', set(u.control_variant_key))
        self.assertNotIn('3:1:T>C', set(u.control_variant_key))

    def test_leave_chromosome_and_target_chromosome_out(self):
        result = matched(self.fixture(), dict(chrom='chr1', unit_id='a', binding=.5))
        self.assertEqual(set(result.chrom), {'chr2', 'chr3'})

    def test_pseudo_targets_are_group_deduplicated_and_order_stable(self):
        f = self.fixture()
        a, b = pseudo_targets(f), pseudo_targets(f.iloc[::-1])
        self.assertTrue(a.unit_id.is_unique)
        self.assertEqual(a.control_variant_key.tolist(), b.control_variant_key.tolist())

    def test_qc_failed_pip_not_used(self):
        f = self.fixture()
        f.loc[1, 'finemap_pip_status'] = 'observed_qc_failed'
        self.assertNotIn('1:2:T>C', set(method_pool(f, 'FINEMAP', 'L').control_variant_key))

    def test_backfill_preserves_original_and_competitor(self):
        chains = pd.DataFrame(dict(
            variant_key=['21:34908600:T>C'] * 2, cell=['K562'] * 2,
            target_gene_id=['ENSG00000159216'] * 2,
            element_id=['chr21:34908344-34908844'] * 2,
            footprint_id=['K562_fp_0057895'] * 2,
            human_tf_symbols=['NFATC3', 'NFATC2'], selected_motif_id=['MA0625.3', 'MA0152.3'],
            tf_tpm_rep1=[16., 1.], tf_tpm_rep2=[18., .7], priority=['P1', 'P3'],
            ai_status=['direction_conflict'] * 2))
        expression = pd.DataFrame(dict(symbol=['NFATC3', 'NFATC2'], TPM_rep1=[16., 1.], TPM_rep2=[18., .7]))
        enriched, selected = backfill(chains, expression, {})
        pd.testing.assert_frame_equal(enriched[chains.columns], chains)
        self.assertEqual(len(selected), 2)
        self.assertIn('not_tested', selected.iloc[1].nfat_calibration_status)
        self.assertEqual(selected.iloc[0].nfat_competing_tf, 'NFATC2')


if __name__ == '__main__':
    unittest.main()
