import importlib.util
import tempfile
import unittest
from pathlib import Path


SPEC = importlib.util.spec_from_file_location(
    "prep", Path(__file__).resolve().parents[1] / "prepare_foodie_three_cell_resources.py"
)
PREP = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(PREP)


class ExpressionTests(unittest.TestCase):
    def parse(self, content):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "input.tsv"
            path.write_text("target_id\ttpm\n" + content)
            return PREP.read_expression(path)

    def test_isoforms_and_controls(self):
        records, controls = self.parse(
            "ENST1.1|ENSG1.2|a|b|T1|G1|\t2\n"
            "ENST2.1|ENSG1.2|a|b|T2|G1|\t3\n"
            "ERCC-00002\t7\nphiX174\t1\n"
        )
        self.assertEqual(PREP.gene_totals(records), {"ENSG1": 5})
        self.assertEqual(controls, {"ERCC-00002": 7, "phiX174": 1})

    def test_duplicate_transcripts_rejected(self):
        with self.assertRaises(AssertionError):
            self.parse("ENST1|ENSG1|a|b|T|G|\t2\nENST1|ENSG1|a|b|T|G|\t2\n")

    def test_unknown_target_rejected(self):
        with self.assertRaises(AssertionError):
            self.parse("unknown\t2\n")

    def test_nonfinite_tpm_rejected(self):
        with self.assertRaises(AssertionError):
            self.parse("ENST1|ENSG1|a|b|T|G|\tnan\n")

    def test_negative_tpm_rejected(self):
        with self.assertRaises(AssertionError):
            self.parse("ENST1|ENSG1|a|b|T|G|\t-1\n")

    def test_replicate_mean_preserves_gene_sums(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "prepared").mkdir()
            rows = []
            for replicate, values in [(1, (2, 4)), (2, (4, 8))]:
                path = root / f"rep{replicate}.tsv"
                path.write_text(
                    "target_id\ttpm\n"
                    f"ENST1|ENSG1|a|b|T1|G1|\t{values[0]}\n"
                    f"ENST2|ENSG2|a|b|T2|G2|\t{values[1]}\n"
                    "ERCC-00002\t7\n"
                )
                rows.append({"path": str(path), "replicate": str(replicate)})
            summary = PREP.expression_pair("test", rows, root)
            self.assertEqual(summary["stable_genes"], 2)
            self.assertIn("ENSG1\t3.0", (root / "prepared/test.mean.genes.tsv").read_text())
            self.assertIn("ENSG2\t6.0", (root / "prepared/test.mean.genes.tsv").read_text())
            self.assertFalse(summary["renormalized"])

    def test_replicate_universe_mismatch_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            rows = []
            for replicate, transcript in [(1, "ENST1"), (2, "ENST2")]:
                path = root / f"rep{replicate}.tsv"
                path.write_text(f"target_id\ttpm\n{transcript}|ENSG1|a|b|T|G|\t2\n")
                rows.append({"path": str(path), "replicate": str(replicate)})
            with self.assertRaises(AssertionError):
                PREP.expression_pair("test", rows, root)


if __name__ == "__main__":
    unittest.main()
