"""Small deterministic tests independent of HPC/public-data availability."""

import io
import json
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fetch_ota_public_resources import HTTPRangeFile
from map_ota_perturbseq_support import bh
import map_ota_perturbseq_support as support_module


class OtaSupportTests(unittest.TestCase):
    def test_bh_missing_and_zero(self):
        np.testing.assert_allclose(bh([.01, .04, .03, np.nan]), [.03, .04, .04, np.nan], equal_nan=True)
        np.testing.assert_allclose(bh([0., 1.]), [0., 1.])
        self.assertTrue(np.isnan(bh([np.nan])[0]))
        with self.assertRaises(ValueError):
            bh([-.1])

    def test_http_range_zip_and_cache(self):
        stream = io.BytesIO()
        with zipfile.ZipFile(stream, "w", zipfile.ZIP_DEFLATED) as archive:
            archive.writestr("data/programs.tsv", "GENE\tP1\nTK1\t0.4\n")
        payload = stream.getvalue()
        with patch("fetch_ota_public_resources.fetch", side_effect=lambda url, start, end: payload[start:end + 1]) as mock:
            handle = HTTPRangeFile("https://example.test/archive.zip", len(payload), block_size=32)
            with zipfile.ZipFile(handle) as archive:
                self.assertEqual(archive.read("data/programs.tsv"), b"GENE\tP1\nTK1\t0.4\n")
            self.assertLessEqual(mock.call_count, (len(payload) + 31) // 32)

    def test_gene_pair_stage_ensembl_rows_complex_and_missing(self):
        """The raw matrices use Ensembl rows, symbols for perturbation columns."""
        chains = pd.DataFrame([
            dict(cell="K562", human_program_id="complex", target_gene_id="ENSG1",
                 chain_id="c1", variant_key="v1", primary_ordinary_priority="P1"),
            dict(cell="GM12878", human_program_id="single", target_gene_id="ENSG1",
                 chain_id="c2", variant_key="v1", primary_ordinary_priority="P1"),
            dict(cell="K562", human_program_id="missing", target_gene_id="ENSG2",
                 chain_id="c3", variant_key="v2", primary_ordinary_priority="P1"),
        ])
        components = pd.DataFrame([
            dict(cell="K562", human_program_id="complex", tf_component="E2F8", gene_id="TF1", source_symbol="E2F8"),
            dict(cell="K562", human_program_id="complex", tf_component="TFDP1", gene_id="TF2", source_symbol="TFDP1"),
            dict(cell="GM12878", human_program_id="single", tf_component="TFDP1", gene_id="TF2", source_symbol="TFDP1"),
            dict(cell="K562", human_program_id="missing", tf_component="UNKNOWN", gene_id="TF9", source_symbol="UNKNOWN"),
        ])
        p_values = pd.DataFrame({"E2F8": [.04, .8], "TFDP1": [.001, .9]}, index=["ENSG1.7", "ENSG2"])
        betas = pd.DataFrame({"E2F8": [.2, .01], "TFDP1": [-.3, -.01]}, index=["ENSG1.7", "ENSG2"])

        def fake_read(path, **kwargs):
            name = Path(path).name
            if name == "all_candidate_chains.tsv.gz":
                return chains.copy()
            if name == "tf_component_identifiers.tsv.gz":
                return components.copy()
            if kwargs.get("nrows") == 0:
                return pd.DataFrame(columns=["GENE", "E2F8", "TFDP1"])
            return (p_values if name == "limma_P_sum.txt" else betas).copy()

        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            (run / "program_mapping").mkdir()
            (run / "program_mapping/input_sha256.json").write_text("{}")
            args = type("Args", (), {"run": run})()
            with patch.object(support_module, "read", side_effect=fake_read), \
                 patch.object(support_module, "verify_extraction"), \
                 patch.object(support_module, "identifiers", return_value=(None, {"ENSG1": "TK1", "ENSG2": "AFMID"}, {})):
                support_module.gene_effects(args)
            output = pd.read_csv(run / "gene_pair_support/unique_candidate_TF_target_perturbations.tsv.gz", sep="\t")
            self.assertTrue(output.loc[output.source_symbol.eq("UNKNOWN"), "knockdown_target_p"].isna().all())
            measured = output.loc[output.gene_pair_measured].set_index("source_symbol")
            self.assertEqual(measured.loc["TFDP1", "target_identifier_basis"], "stable_ensembl_id")
            np.testing.assert_allclose(measured.loc[["TFDP1", "E2F8"], "q_K562_candidate_pairs"], [.002, .04])
            summary = json.loads((run / "gene_pair_support/summary.json").read_text())
            self.assertEqual(summary["K562_significant_nonself_pairs"], 2)
            self.assertEqual(summary["K562_P1_variants_with_significant_component"], 1)
            self.assertTrue(summary["independent_q_recalculation_passed"])


if __name__ == "__main__":
    unittest.main()
