"""Check that compact Atlas exports retain allele identity and missingness."""

import importlib.util
from pathlib import Path
import unittest

import polars as pl

path = Path(__file__).with_name("run_erythroid14.py")
spec = importlib.util.spec_from_file_location("runner", path)
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)


class CompactAtlasTests(unittest.TestCase):
    def frame(self):
        return pl.DataFrame({
            "chrom": ["1", "1", "1", "1"], "pos": [10, 10, 10, 10],
            "ref": ["A"] * 4, "alt": ["C", "G", "G", "C"],
            "scorer": ["AVI_SCORE", "AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE", "AVI_SCORE_FEATURE_IMPORTANCE"],
            "scores": [[0.0], [2.5], [0.7, None], [-0.4, 0.0]],
            "quantiles": [[0.0], [0.99], None, None],
            "score_missing": ["{}", "{}", '{"1":"nan"}', "{}"],
        })

    def test_reordered_alleles_and_missing_attributions(self):
        x = runner.compact_atlas(self.frame()).sort("alt")
        self.assertEqual(x["atlas_avi_raw"].to_list(), [0.0, 2.5])
        self.assertEqual(x["atlas_avi_feature_importance"].to_list(), [[-0.4, 0.0], [0.7, None]])
        self.assertAlmostEqual(x["atlas_avi_phred_from_api_cdf"][1], 20.0)
        self.assertEqual(x["atlas_avi_feature_importance_missing"][1], '{"1":"nan"}')

    def test_duplicate_observations_rejected(self):
        x = self.frame()
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            runner.compact_atlas(pl.concat([x, x.head(1)]))


if __name__ == "__main__":
    unittest.main()
