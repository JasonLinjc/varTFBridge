import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from prepare import MANIFEST, write_tsv
from release_gate import classify


class GateTests(unittest.TestCase):
    def setup_root(self, root):
        rows = [dict(zip(MANIFEST, [i, "t", f"l{i}", 1, 1, 2000000,
                                    f"rs{i}", 1000000, 1e-10, 10, 1500])) for i in range(2)]
        write_tsv(root / "run_metadata/smoke_loci.tsv", rows, MANIFEST)

    def test_nonconvergence_is_quarantined_not_passed(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.setup_root(root)
            with patch("release_gate.evaluate", side_effect=[
                (dict(execution="both_methods_executed", qc_flags="susie_nonconvergence"), [1], [1]),
                (dict(execution="both_methods_executed", qc_flags=""), [1], [1])]):
                self.assertEqual(classify(root), (1, 1))
            self.assertIn("l0", (root / "run_metadata/smoke_quarantine.tsv").read_text())
            self.assertNotIn("l0", (root / "run_metadata/validated_smoke_loci.tsv").read_text())

    def test_invalid_output_blocks_release(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.setup_root(root)
            with patch("release_gate.evaluate", return_value=(
                    dict(execution="both_methods_executed", qc_flags="susie_invalid_pip"), [1], [1])):
                with self.assertRaises(RuntimeError):
                    classify(root)
            self.assertFalse((root / "run_metadata/validated_smoke_loci.tsv").exists())

    def test_deferral_requires_prior_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.setup_root(root)
            path = root / "loci/l0/pre_psd_recovery/susie/diagnostics.tsv"
            write_tsv(path, [dict(metric="converged", value="FALSE")], ["metric", "value"])
            with patch("release_gate.evaluate", return_value=(
                    dict(execution="both_methods_executed", qc_flags=""), [1], [1])):
                self.assertEqual(classify(root, ["l0"]), (1, 1))
                write_tsv(path, [dict(metric="converged", value="TRUE")], ["metric", "value"])
                with self.assertRaises(RuntimeError):
                    classify(root, ["l0"])

    def test_no_converged_smoke_blocks_release(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.setup_root(root)
            with patch("release_gate.evaluate", return_value=(
                    dict(execution="both_methods_executed", qc_flags="susie_nonconvergence"), [1], [1])):
                with self.assertRaises(RuntimeError):
                    classify(root)


if __name__ == "__main__":
    unittest.main()
