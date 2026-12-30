import unittest

from prioritize_integrated import tier_for


def row(f, g, flags=''):
    return dict(finemap_pip=str(f), gctb_PIP=str(g), selection_qc_flags=flags)


class PriorityTests(unittest.TestCase):
    def test_no_cross_trait_pip_pooling(self):
        tier, _ = tier_for([row(.99,.01), row(.01,.99)])
        self.assertTrue(tier.startswith('D_'))

    def test_flagged_dual_not_primary(self):
        tier, _ = tier_for([row(.99,.99,'kmax10_saturation_screen')])
        self.assertTrue(tier.startswith('B_'))

    def test_missing_gctb_not_corroboration(self):
        tier, _ = tier_for([row(.99,'','gctb_not_uniquely_matched')])
        self.assertTrue(tier.startswith('D_'))

    def test_clean_support_not_tainted_by_other_trait(self):
        clean = row(.95,.96)
        tier, supports = tier_for([clean, row(1,1,'gctb_rhat_flag')])
        self.assertTrue(tier.startswith('A_'))
        self.assertEqual(supports, [clean])


if __name__ == '__main__':
    unittest.main()
