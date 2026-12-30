"""Small synthetic checks for missing SNPs, allele swaps and threshold counts."""
import argparse
from pathlib import Path
import tempfile
import unittest

import pandas as pd

from compare_blood15_gctb_runs import COLS, compare_one


class ComparisonTest(unittest.TestCase):
    def test_index_collision_with_different_snp_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "new_compact").mkdir()
            old = pd.DataFrame([[1, "rs1", "A", "G", .9, .1, 1., 100]], columns=COLS)
            new = old.copy()
            new["Name"] = "rs999"
            old.to_csv(root / "MCH.snpRes", sep="\t", index=False)
            new.to_csv(root / "new_compact" / "test.tsv.gz", sep="\t", index=False)
            (root / "new_compact" / "test.tsv.complete").write_text("complete\n")
            args = argparse.Namespace(out=root, old=root, wait_for_download=False)
            with self.assertRaisesRegex(ValueError, "Index/name mismatch"):
                compare_one("MCH", "test", args, set())

    def test_overlap_and_swapped_effects(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "new_compact").mkdir()
            old = pd.DataFrame([
                [1, "rs1", "A", "G", 0.95, 0.2, 1.01, 100],
                [2, "rs2", "C", "T", 0.9, 0.1, 1.03, 200],
                [4, "rs4", "G", "T", 0.01, 0.01, 1.3, 400],
            ], columns=COLS)
            new = pd.DataFrame([
                [1, "rs1", "G", "A", 0.95, -0.2, 1.01, 100],
                [3, "rs3", "C", "T", 0.91, 0.1, 1.03, 300],
                [4, "rs4", "G", "T", 0.01, 0.01, 1.02, 400],
            ], columns=COLS)
            old.to_csv(root / "MCH.snpRes", sep="\t", index=False)
            new.to_csv(root / "new_compact" / "test.tsv.gz", sep="\t", index=False)
            (root / "new_compact" / "test.tsv.complete").write_text("complete\n")
            args = argparse.Namespace(out=root, old=root, wait_for_download=False)
            result = compare_one("MCH", "test", args, {"rs4"})
            self.assertEqual(result["shared_snps"], 2)
            self.assertEqual(result["both_ge_0.9"], 1)
            self.assertEqual(result["old_ge_0.9_absent_new"], 1)
            self.assertEqual(result["new_ge_0.9_absent_old"], 1)
            self.assertEqual(result["swapped_alleles"], 1)
            self.assertEqual(result["both_ge_0_9_sign_agree"], 1)
            detail = pd.read_csv(root / "MCH__test.high_pip_union.tsv", sep="\t")
            self.assertAlmostEqual(detail.loc[detail.snp == "rs1", "new_effect_aligned_to_old_a1"].iloc[0], 0.2)
            self.assertTrue(pd.isna(detail.loc[detail.snp == "rs2", "new_pip"].iloc[0]))


if __name__ == "__main__":
    unittest.main()
