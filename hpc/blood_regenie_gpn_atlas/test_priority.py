"""Scientific checks for significant-first ordering without lost variant coverage."""

import importlib.util
import json
from pathlib import Path
import tempfile
import threading
import unittest

import pandas as pd
import polars as pl

spec = importlib.util.spec_from_file_location("priority", Path(__file__).with_name("run_erythroid14_priority.py"))
priority = importlib.util.module_from_spec(spec)
spec.loader.exec_module(priority)
KEYS = priority.KEYS


def variants():
    return pl.DataFrame({"chrom": ["1"] * 4, "pos": [10, 10, 20, 30],
                         "ref": ["A"] * 4, "alt": ["C", "G", "C", "C"]})


def raw_scores(keys):
    rows = []
    for row in keys.iter_rows(named=True):
        for scorer in priority.SCORERS:
            avi = scorer == "AVI_SCORE"
            rows.append(dict(row, scorer=scorer, scores=[0.0] if avi else [0.1, None],
                             quantiles=[0.9] if avi else None,
                             score_missing="{}" if avi else '{"1":"nan"}'))
    return pl.DataFrame(rows)


class PriorityTests(unittest.TestCase):
    def test_exact_alleles_cached_significant_and_remaining_partition(self):
        union = variants()
        sig = union.head(2)
        cache = union[[0, 3]]
        first, rest = priority.split_queues(union, sig, cache)
        self.assertEqual(first.rows(), union[[1]].rows())
        self.assertEqual(rest.rows(), union[[2]].rows())
        self.assertEqual(pl.concat([cache, first, rest]).unique().height, 4)
        with self.assertRaisesRegex(ValueError, "unique"):
            priority.split_queues(union, sig, pl.concat([cache, cache]))

    def test_missing_scorer_requeried_but_null_component_cached(self):
        raw = raw_scores(variants().head(2)).head(3)
        self.assertEqual(priority.completed_keys(raw).rows(), variants().head(1).rows())
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            priority.completed_keys(pl.concat([raw, raw.head(1)]))

    def test_priority_end_to_end_and_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            runner = priority.PriorityRun.__new__(priority.PriorityRun)
            runner.root = root
            runner.manifest = pd.DataFrame({"trait": ["t1", "t2"]})
            runner.control = root / "driver_v3"
            runner.control.mkdir()
            runner.export_lock = threading.Lock()
            runner.status = lambda *a, **k: None
            union = variants()
            (root / "variants").mkdir()
            union.write_parquet(root / "variants/union.parquet")
            for t, pvals in [("t1", [8, 7, 4, 9]), ("t2", [9, 10, 0, 1])]:
                dest = root / "prepared" / t
                dest.mkdir(parents=True)
                (dest / "config.json").write_text('{}')
                union.with_columns(pl.Series("LOG10P", [str(x) for x in pvals]),
                                   pl.lit("ready").alias("annotation_status"),
                                   pl.lit(t).alias("trait")).write_parquet(dest / "part-000000.parquet")
            (root / "atlas").mkdir()
            raw_scores(union.head(1)).write_parquet(root / "atlas/batch-000000.parquet")
            runner.prepare_queues()
            counts = json.loads((runner.queues / "complete.json").read_text())["counts"]
            self.assertEqual(counts, dict(all_common_snvs=4, significant_snvs=3, cached_snvs=1,
                                         priority_pending=2, remaining_pending=1, significant_already_cached=1))
            before = priority.annotation.identity(runner.queues / "priority.parquet")
            runner.prepare_queues()
            self.assertEqual(before, priority.annotation.identity(runner.queues / "priority.parquet"))
            dest = root / "atlas_priority"
            dest.mkdir()
            raw_scores(pl.read_parquet(runner.queues / "priority.parquet")).write_parquet(dest / "batch-000000.parquet")
            runner.compact_phase("priority")
            runner.export_priority()
            report = json.loads((root / "priority_results/status.json").read_text())
            self.assertEqual(report["trait_association_rows"], {"t1": 2, "t2": 2})
            self.assertEqual(report["unique_common_snvs"], 3)
            self.assertEqual(report["gpn_pending_variants"], {"P": 3, "M": 3, "V": 3})
            self.assertFalse(report["all_gpn_lookups_complete"])
            table = pl.read_parquet(root / "priority_results/variant_annotations.parquet")
            self.assertEqual(table["atlas_avi_feature_importance"].to_list(), [[0.1, None]] * 3)
            sig = pl.read_parquet(runner.queues / "significant.parquet").filter(pl.col("pos") == 10).sort("alt")
            self.assertEqual(sig["significant_traits"].to_list(), [["t1", "t2"], ["t2"]])


if __name__ == "__main__":
    unittest.main()
