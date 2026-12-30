import csv
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from dispatch import inventory, submit
from prepare import MANIFEST, write_tsv


class DispatchTests(unittest.TestCase):
    def test_inventory_and_submission(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "qc").mkdir()
            traits = [dict(task_id=i, trait=f"t{i}") for i in range(29)]
            write_tsv(root / "run_metadata/traits_29.tsv", traits, ["task_id", "trait"])
            for i, t in enumerate(traits):
                row = dict(zip(MANIFEST, [0, t["trait"], f"l{i}", 1, 1, 2000000,
                                         f"rs{i}", 1000000, 1e-10, 10,
                                         40000 if i == 0 else 1500]))
                write_tsv(root / "trait_manifests" / f"{t['trait']}.tsv", [row], MANIFEST)
                (root / "qc" / f"{t['trait']}.json").write_text(
                    json.dumps(dict(analysis_n=408112, counts=dict(regions=1))))
            eligible, summary = inventory(root)
            self.assertEqual(summary["total_loci"], 29)
            self.assertEqual(summary["eligible_loci"], 28)
            self.assertEqual(summary["size_review"], 1)
            with patch("dispatch.subprocess.check_output", side_effect=["10", "11"]) as mocked:
                submit(root, Path("/workflow"), eligible)
            self.assertEqual(mocked.call_count, 2)
            args = mocked.call_args_list[1].args[0]
            self.assertIn("--dependency=afterok:10", args)
            self.assertTrue(any("release_gate.py" in x for x in args))
            with self.assertRaises(RuntimeError):
                submit(root, Path("/workflow"), eligible)


if __name__ == "__main__":
    unittest.main()
