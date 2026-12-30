import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from prepare import MANIFEST, write_tsv
from streaming import candidates, check_suffix, fingerprint, marker, resource_memory, tick


class StreamingTests(unittest.TestCase):
    def setup_root(self, root, n=3):
        rows = [dict(zip(MANIFEST, [i, "trait", f"l{i}", 1, 1, 2000000,
                                    f"rs{i}", 1000000, 1e-10, 10, 1500])) for i in range(n)]
        plan = root / "run_metadata/rolling_loci.tsv"
        write_tsv(plan, rows, MANIFEST)
        (root / "status").mkdir()
        state = dict(phase="active", offset=0, plan_sha256=fingerprint(plan),
                     script_hashes={}, jobs={}, max_jobs=32, legacy_array="90")
        (root / "run_metadata/streaming_state.json").write_text(json.dumps(state))
        return rows, state

    def ready(self, root, locus, stage):
        loc = root / "loci" / locus
        names = (["ld_prepared.success", "summary.tsv", "ld.ld", "finemap/master"]
                 if stage == "ld" else [f"{stage}/success", f"{stage}/" +
                                        ("pip.tsv" if stage == "susie" else "output.snp")])
        for name in names:
            path = loc / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("ok\n")

    def test_independent_methods_and_failed_susie(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rows, _ = self.setup_root(root, 1)
            self.ready(root, "l0", "ld")
            self.assertEqual([s for _, s in candidates(root, rows, {})], ["susie", "finemap"])
            self.assertEqual([s for _, s in candidates(root, rows, {"l0:susie": {"state": "FAILED"}})], ["finemap"])

    def test_failed_ld_blocks_only_its_locus(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rows, _ = self.setup_root(root, 2)
            self.assertEqual([(r["locus_id"], s) for r, s in candidates(
                root, rows, {"l0:ld": {"state": "OUT_OF_MEMORY"}})], [("l1", "ld")])

    def test_partial_marker_cannot_release_methods(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rows, _ = self.setup_root(root, 1)
            self.ready(root, "l0", "ld")
            (root / "loci/l0/summary.tsv").unlink()
            self.assertFalse(marker(root, "l0", "ld"))
            self.assertEqual(candidates(root, rows, {"l0:ld": {"state": "COMPLETED"}}), [])

    def test_slot_refill_does_not_wait_for_legacy(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.setup_root(root)
            with patch("streaming.queue", return_value=[["90_17", "90", "RUNNING"]]), patch(
                "streaming.subprocess.check_output", side_effect=["101", "102", "103"]) as call:
                self.assertFalse(tick(root, Path("/scripts")))
                self.assertEqual(call.call_count, 3)
                self.assertIn("--mem=64G", call.call_args_list[0].args[0])
                self.assertEqual(call.call_args_list[0].args[0][-2:], ["ld", "0"])
            with patch("streaming.queue", return_value=[[str(j), str(j), "RUNNING"] for j in [101, 102, 103]]), patch(
                "streaming.subprocess.check_output") as call:
                tick(root, Path("/scripts"))
                call.assert_not_called()

    def test_global_cap_counts_legacy(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.setup_root(root, 40)
            with patch("streaming.queue", return_value=[[f"90_{i}", "90", "RUNNING"] for i in range(31)]), patch(
                "streaming.subprocess.check_output", return_value="101") as call:
                tick(root, Path("/scripts"))
                self.assertEqual(call.call_count, 1)

    def test_uncertain_submission_is_not_retried(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.setup_root(root)
            with patch("streaming.queue", return_value=[]), patch(
                "streaming.subprocess.check_output", return_value="unexpected"):
                with self.assertRaises(RuntimeError):
                    tick(root, Path("/scripts"))
            with patch("streaming.queue", return_value=[]), patch(
                "streaming.subprocess.check_output") as call:
                with self.assertRaises(RuntimeError):
                    tick(root, Path("/scripts"))
                call.assert_not_called()

    def test_failed_method_does_not_block_independent_method(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, state = self.setup_root(root, 1)
            self.ready(root, "l0", "ld")
            state["jobs"] = {"l0:susie": dict(stage="susie", state="SUBMITTED", job_id="100")}
            (root / "run_metadata/streaming_state.json").write_text(json.dumps(state))
            with patch("streaming.queue", return_value=[]), patch("streaming.terminal_state", return_value="TIMEOUT"), patch(
                "streaming.subprocess.check_output", return_value="101") as call:
                tick(root, Path("/scripts"))
                self.assertEqual(call.call_args.args[0][-2:], ["finemap", "0"])
            self.assertTrue((root / "status/l0.failed").exists())

    def test_memory_tiers(self):
        self.assertEqual([resource_memory(n) for n in [5000, 5001, 15000, 15001, 30000]], [64, 128, 128, 256, 256])

    def test_completed_smoke_is_reused_but_partial_output_blocks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rows, _ = self.setup_root(root, 1)
            self.ready(root, "l0", "finemap")
            with self.assertRaises(RuntimeError):
                check_suffix(root, rows)
            self.ready(root, "l0", "susie")
            check_suffix(root, rows)
            self.assertEqual(candidates(root, rows, {}), [])


if __name__ == "__main__":
    unittest.main()
