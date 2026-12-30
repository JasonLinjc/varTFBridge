import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from prepare import MANIFEST, write_tsv
from rolling import advance, initialize, job_finished


class RollingTests(unittest.TestCase):
    def setup_root(self, root, n=300):
        rows = [dict(zip(MANIFEST, [i, "trait", f"l{i}", 1, 1, 2000000,
                                    f"rs{i}", 1000000, 1e-10, 10, 1500])) for i in range(n)]
        write_tsv(root / "run_metadata/all_loci.tsv", rows, MANIFEST)

    def test_one_array_and_successor_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.setup_root(root)
            with patch("rolling.subprocess.check_call"), patch(
                    "rolling.subprocess.check_output", side_effect=["100", "101"]) as calls:
                advance(root, Path("/workflow"))
            self.assertEqual(calls.call_count, 2)
            self.assertIn("--array=0-127%16", calls.call_args_list[0].args[0])
            self.assertIn("--dependency=afterany:100", calls.call_args_list[1].args[0])
            state = json.loads((root / "run_metadata/rolling_state.json").read_text())
            self.assertEqual(state["next_offset"], 128)
            with patch("rolling.subprocess.check_call"), patch("rolling.job_finished", return_value=False), patch(
                    "rolling.subprocess.check_output") as calls:
                advance(root, Path("/workflow"))
                calls.assert_not_called()
            with patch("rolling.subprocess.check_call"), patch("rolling.job_finished", return_value=True), patch(
                    "rolling.subprocess.check_output", side_effect=["102", "103"]):
                advance(root, Path("/workflow"), after_job="100")
            state = json.loads((root / "run_metadata/rolling_state.json").read_text())
            self.assertEqual(state["next_offset"], 256)
            self.assertEqual(state["completed_batches"], ["100"])
            with patch("rolling.subprocess.check_call"), patch("rolling.subprocess.check_output") as calls:
                advance(root, Path("/workflow"), after_job="100")
                calls.assert_not_called()

    def test_partial_submission_recovery(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.setup_root(root)
            with patch("rolling.subprocess.check_call"), patch("rolling.subprocess.check_output",
                    side_effect=["100", subprocess.CalledProcessError(1, "sbatch")]):
                with self.assertRaises(subprocess.CalledProcessError):
                    advance(root, Path("/workflow"))
            with patch("rolling.subprocess.check_call"), patch("rolling.job_finished", return_value=False), patch(
                    "rolling.subprocess.check_output", return_value="101") as calls:
                advance(root, Path("/workflow"))
                self.assertEqual(calls.call_count, 1)
                self.assertIn("--dependency=afterany:100", calls.call_args.args[0])

    def test_quarantined_locus_not_scheduled(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.setup_root(root, n=2)
            write_tsv(root / "run_metadata/smoke_quarantine.tsv", [dict(locus_id="l0")], ["locus_id"])
            _, state, rows = initialize(root, 128)
            self.assertEqual([r["locus_id"] for r in rows], ["l1"])
            self.assertEqual(state["quarantined_loci"], ["l0"])

    def test_final_collection_and_plan_immutability(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.setup_root(root, n=2)
            with patch("rolling.subprocess.check_call"), patch("rolling.subprocess.check_output", side_effect=["100", "101"]):
                advance(root, Path("/workflow"))
            with patch("rolling.job_finished", return_value=True), patch("rolling.subprocess.check_call") as calls, patch(
                    "rolling.subprocess.check_output") as submit:
                advance(root, Path("/workflow"), after_job="100")
                submit.assert_not_called()
                self.assertEqual(calls.call_count, 2)
            plan = root / "run_metadata/rolling_loci.tsv"
            plan.write_text(plan.read_text() + "\n")
            with self.assertRaises(RuntimeError):
                initialize(root, 128)

    def test_terminal_scheduler_states(self):
        with patch("rolling.subprocess.check_output", side_effect=["100 RUNNING\n", "COMPLETED|\n"]):
            self.assertFalse(job_finished("100"))
        with patch("rolling.subprocess.check_output", side_effect=["200 RUNNING\n", "COMPLETED|\nFAILED|\n"]):
            self.assertTrue(job_finished("100"))
        with patch("rolling.subprocess.check_output", side_effect=["", ""]):
            with self.assertRaises(RuntimeError):
                job_finished("100")


if __name__ == "__main__":
    unittest.main()
