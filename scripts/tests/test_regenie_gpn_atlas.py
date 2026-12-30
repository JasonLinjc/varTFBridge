"""Scientific safeguards for allele-aware whole-panel annotation."""

import argparse
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd
import polars as pl
import numpy as np

SCRIPT = Path(__file__).resolve().parents[1] / "annotate_regenie_gpn_atlas.py"
spec = importlib.util.spec_from_file_location("annotation", SCRIPT)
annotation = importlib.util.module_from_spec(spec)
spec.loader.exec_module(annotation)


class AnnotationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.fa = self.root / "hg38.fa"
        self.fa.write_text(">chr1\nACGT\nACGT\n")
        Path(str(self.fa) + ".fai").write_text("chr1\t8\t6\t4\t5\n")
        self.ref = annotation.Reference(self.fa)

    def tearDown(self):
        self.tmp.cleanup()

    def row(self, **kwargs):
        row = dict(CHROM="1", GENPOS="1", ID="example", ALLELE0="A",
                   ALLELE1="C", A1FREQ="0.2", TEST="ADD", BETA="-0.00100",
                   SE="0.00010", p_regenie="0", N="469409", LOG10P="400")
        return dict(row, **kwargs)

    def normalized(self, *rows):
        return annotation.normalize(pd.DataFrame(rows), self.ref, 0.01)

    def test_fasta_line_boundaries(self):
        rows = [self.row(GENPOS=str(i), ALLELE0=base, ALLELE1="T" if base != "T" else "G")
                for i, base in enumerate("ACGTACGT", 1)]
        self.assertEqual(self.normalized(*rows)["ref"].to_list(), list("ACGTACGT"))

    def test_swapped_alleles_preserve_original_effect(self):
        result = self.normalized(self.row(), self.row(ALLELE0="C", ALLELE1="A"))
        self.assertEqual(result["variant_key"].to_list(), ["1:1:A:C"] * 2)
        self.assertEqual(result["effect_allele_is_alt"].to_list(), [True, False])
        self.assertEqual(result["BETA"].to_list(), ["-0.00100"] * 2)
        self.assertEqual(result["p_regenie"].to_list(), ["0"] * 2)
        self.assertEqual(result["N"].to_list(), ["469409"] * 2)

    def test_palindrome_allowed_with_literal_reference(self):
        result = self.normalized(self.row(ALLELE1="T", A1FREQ="0.5"))
        self.assertEqual(result["variant_key"][0], "1:1:A:T")

    def test_no_strand_guess(self):
        result = self.normalized(self.row(ALLELE0="T", ALLELE1="G"))
        self.assertEqual(result["annotation_status"][0], "reference_mismatch")

    def test_maf_inclusive_both_alleles(self):
        result = self.normalized(*(self.row(A1FREQ=x) for x in ["0.01", "0.99", "0.999", "-1", "nan"]))
        self.assertEqual(result["annotation_status"].to_list(),
                         ["ready", "ready", "below_maf_threshold", "invalid_frequency", "invalid_frequency"])

    def test_invalid_and_unsupported_retained(self):
        result = self.normalized(self.row(ALLELE1="AC"), self.row(GENPOS="1.5"),
                                 self.row(GENPOS="20"), self.row(TEST="DOM"))
        self.assertEqual(result.height, 4)
        self.assertEqual(result["annotation_status"].to_list(),
                         ["unsupported_non_snv", "invalid_position", "reference_unavailable", "non_additive_test"])

    def test_multiallelic_site_keeps_distinct_keys(self):
        result = self.normalized(self.row(), self.row(ALLELE1="G"))
        self.assertEqual(result["variant_key"].n_unique(), 2)

    def test_incomplete_manifest_refused(self):
        source = self.root / "regenie.tsv"
        source.write_text("example")
        manifest = self.root / "manifest.tsv"
        manifest.write_text(f"trait\tsource_file\nmean_corpuscular_hemoglobin\t{source}\n")
        with self.assertRaisesRegex(ValueError, "29-trait"):
            annotation.read_manifest(manifest)
        self.assertEqual(len(annotation.read_manifest(manifest, partial=True)), 1)

    def test_checkpoint_rejects_different_inputs(self):
        annotation.checkpoint(self.root / "out", {"maf": 0.01})
        with self.assertRaisesRegex(ValueError, "changed"):
            annotation.checkpoint(self.root / "out", {"maf": 0.05})

    def test_unavailable_atlas_features_remain_null_with_reason(self):
        values, missing = annotation.nullable_score_vector([0, -0.5, np.nan, np.inf, -np.inf])
        self.assertEqual(values, [0.0, -0.5, None, None, None])
        self.assertEqual(json.loads(missing),
                         {"2": "nan", "3": "positive_infinity", "4": "negative_infinity"})

    def test_exact_score_join_missing_and_independent_absllr(self):
        variants = pl.DataFrame({"chrom": ["1", "1"], "pos": [1, 1],
                                 "ref": ["A", "A"], "alt": ["C", "G"]})
        variant_file = self.root / "variants.parquet"
        variants.write_parquet(variant_file)
        path = self.root / "resources/gpn-star-hg38-p243-200m/llr"
        path.mkdir(parents=True)
        # A/G is absent, C/A at the same position must not match A/C.
        pl.DataFrame({"chrom": ["1", "1"], "pos": [1, 1], "ref": ["A", "C"],
                      "alt": ["C", "A"], "llr_calibrated": [2.5, 99.0],
                      "abs_llr_calibrated": [-1.7, 99.0]}).write_parquet(path / "llr_chr1.parquet")
        args = argparse.Namespace(variants=str(variant_file), output=str(self.root / "gpn"),
                                  models=["P"], score_root=str(self.root / "resources"), revision="a" * 40)
        annotation.gpn(args)
        result = pl.read_parquet(self.root / "gpn/gpn_P_chr1.parquet")
        self.assertEqual(result["gpn_P_abs_llr_calibrated"].to_list(), [-1.7, None])
        self.assertEqual(result["gpn_P_status"].to_list(), ["matched", "not_in_resource"])
        annotation.gpn(args)  # Completed shard can resume.

    def test_atlas_nested_join_preserves_rows_and_gene_contexts(self):
        prepared = self.root / "prepared"
        scores = self.root / "atlas"
        prepared.mkdir()
        scores.mkdir()
        frame = self.normalized(self.row(), self.row(), self.row(ALLELE1="AC"))
        frame.write_parquet(prepared / "part-000000.parquet")
        (prepared / "complete.json").write_text("{}")
        (prepared / "config.json").write_text("{}")
        pl.DataFrame({"chrom": ["1", "1"], "pos": [1, 1], "ref": ["A", "A"],
                      "alt": ["C", "C"], "scorer": ["expression", "expression"],
                      "scores": [[0.5, -0.4], [0.1, 0.2]],
                      "observation_metadata": ['{"gene_id":"GENE1"}', '{"gene_id":"GENE2"}']}
                     ).write_parquet(scores / "batch-000000.parquet")
        annotation.join_atlas(argparse.Namespace(prepared=str(prepared),
                              atlas_scores=[str(scores)], output=str(self.root / "joined")))
        result = pl.read_parquet(self.root / "joined/part-000000.parquet")
        self.assertEqual(result.height, 3)
        self.assertEqual(result["atlas_annotations"].list.len().to_list(), [2, 2, None])
        self.assertEqual(result["atlas_status"].to_list(),
                         ["scores_returned", "scores_returned", "unsupported_non_snv"])

    def test_static_avi_tabix_exact_alleles_and_zero_scores(self):
        import pysam

        raw = self.root / "avi.tsv"
        raw.write_text("#chrom\tpos\tref\talt\traw_score\tphred\n"
                       "chr1\t1\tA\tC\t-0.7\t0\n"
                       "chr1\t1\tA\tT\t1.1\t20\n"
                       "chr1\t2\tC\tA\t0.8\t10\n")
        zipped = str(raw) + ".gz"
        pysam.tabix_compress(str(raw), zipped)
        pysam.tabix_index(zipped, seq_col=0, start_col=1, end_col=1, zerobased=False)
        variants = self.normalized(self.row(), self.row(ALLELE1="G"), self.row(ALLELE1="T"))
        variants.select(annotation.KEYS).write_parquet(self.root / "variants.parquet")
        args = argparse.Namespace(resource=zipped, index=None, kind="avi", columns=None,
                                  window_bp=10, variants=str(self.root / "variants.parquet"),
                                  output=str(self.root / "avi_scores"))
        annotation.tabix_scores(args)
        result = pl.read_parquet(self.root / "avi_scores/atlas_avi_chr1.parquet").sort("alt")
        self.assertEqual(result["atlas_avi_raw_score"].to_list(), [-0.7, None, 1.1])
        self.assertEqual(result["atlas_avi_phred"].to_list(), [0.0, None, 20.0])
        self.assertEqual(result["atlas_avi_status"].to_list(), ["matched", "not_in_resource", "matched"])
        prepared = self.root / "prepared"
        prepared.mkdir()
        variants.write_parquet(prepared / "part-000000.parquet")
        (prepared / "complete.json").write_text("{}")
        (prepared / "config.json").write_text("{}")
        annotation.join_tabix(argparse.Namespace(prepared=str(prepared), scores=[args.output],
                                                output=str(self.root / "combined")))
        joined = pl.read_parquet(self.root / "combined/part-000000.parquet")
        self.assertEqual(joined.height, variants.height)
        self.assertEqual(joined["BETA"].to_list(), variants["BETA"].to_list())


if __name__ == "__main__":
    unittest.main()
