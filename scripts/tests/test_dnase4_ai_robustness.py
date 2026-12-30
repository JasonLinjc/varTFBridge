"""Check that orientation/position failures cannot disappear in aggregation."""
import sys
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from collect_dnase4_ai import direction_set, summarize_contexts
from prepare_dnase4_ai import sequence_pair


class RobustnessTests(unittest.TestCase):
    def test_forward_alleles_and_three_reporter_positions(self):
        genome = {"chr1": "A" * 300 + "C" + "A" * 300}
        for shift in (0, -20, 20):
            pair = sequence_pair(genome, "1:301:C>T", 200, shift)
            self.assertEqual(pair["offset"], 100 + shift)
            self.assertEqual(pair["ref"][100 + shift], "C")
            self.assertEqual(pair["alt"][100 + shift], "T")
            self.assertEqual(sum(a != b for a, b in zip(pair["ref"], pair["alt"])), 1)

    def test_reverse_shift_failure_survives_legacy_and_all_context_flags(self):
        rows = []
        for shift in (0, -20, 20):
            for ori in ("forward", "reverse"):
                rows.append(dict(edit_id="x", model="legnet", assay="LentiMPRA", shift=shift,
                                 orientation=ori, effect=-1 if shift == 20 and ori == "reverse" else 1))
        p = summarize_contexts(pd.DataFrame(rows))
        self.assertTrue(p.legacy_robust.iloc[0])
        self.assertFalse(p.all_context_sign_stable.iloc[0])
        self.assertTrue(p.position_robustness_assessed.iloc[0])

    def test_accessibility_one_position_is_not_cross_position_test(self):
        f = pd.DataFrame([dict(edit_id="x", model="chrombpnet", assay="DNASE", shift=0,
                               orientation=o, effect=-1) for o in ("forward", "reverse")])
        p = summarize_contexts(f)
        self.assertEqual(p.position_contexts.iloc[0], 1)
        self.assertFalse(p.position_robustness_assessed.iloc[0])

    def test_endpoint_conflict_is_retained(self):
        f = pd.DataFrame(dict(effect=[1., -1.], legacy_robust=[True, True]))
        self.assertEqual(direction_set(f), "conflict")
        self.assertEqual(direction_set(f, True), "conflict")


if __name__ == "__main__":
    unittest.main()
