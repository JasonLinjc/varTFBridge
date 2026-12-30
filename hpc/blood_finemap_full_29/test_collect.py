import tempfile
import unittest
from pathlib import Path

from collect import evaluate


class CollectorTests(unittest.TestCase):
    def test_completion_is_not_scientific_qc_pass(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            loc = root / "loci/l1"
            (loc / "susie").mkdir(parents=True)
            (loc / "finemap").mkdir()
            (root / "status").mkdir()
            (root / "status/l1.complete").write_text("executed\n")
            (loc / "susie/success").write_text("yes\n")
            (loc / "finemap/success").write_text("yes\n")
            (loc / "susie/pip.tsv").write_text("rsid\tpip\nrs1\t0.9\n")
            (loc / "finemap/output.snp").write_text("index rsid prob\n1 rs1 0.8\n")
            (loc / "susie/diagnostics.tsv").write_text(
                "metric\tvalue\nconverged\tFALSE\nrss_mismatch_status\tpending_large_locus\n"
                "boundary_review\tTRUE\ncausal_limit_review\tTRUE\n")
            info, s, f = evaluate(root, dict(locus_id="l1", n_variants_raw="100"))
            self.assertEqual(info["execution"], "both_methods_executed")
            self.assertIn("susie_nonconvergence", info["qc_flags"])
            self.assertIn("boundary_review", info["qc_flags"])
            self.assertIn("quarantined_nonconverged", info["release_status"])


if __name__ == "__main__":
    unittest.main()
