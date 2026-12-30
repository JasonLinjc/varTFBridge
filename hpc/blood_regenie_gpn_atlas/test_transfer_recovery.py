"""Transfer recovery must preserve fail-fast scientific validation."""
import importlib.util
from pathlib import Path
import subprocess
import unittest
from unittest.mock import patch

spec = importlib.util.spec_from_file_location("resilient", Path(__file__).with_name("run_erythroid14_resilient.py"))
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class RecoveryTests(unittest.TestCase):
    def runner(self):
        runner = module.ResilientRun.__new__(module.ResilientRun)
        runner.status = lambda *args, **kwargs: None
        return runner

    def test_transient_tls_failure_retries_then_resumes(self):
        error = subprocess.CalledProcessError(35, ["curl", "https://example.org/public.parquet"])
        with patch.object(module.priority.PriorityRun, "gpn", side_effect=[error, None]) as run:
            with patch.object(module.time, "sleep") as sleep:
                self.runner().gpn()
        self.assertEqual(run.call_count, 2)
        sleep.assert_called_once_with(300)

    def test_annotation_and_integrity_failures_are_not_retried(self):
        errors = [ValueError("checksum mismatch"), subprocess.CalledProcessError(1, ["python", "annotate.py"])]
        for error in errors:
            with patch.object(module.priority.PriorityRun, "gpn", side_effect=error):
                with patch.object(module.time, "sleep") as sleep:
                    with self.assertRaises(type(error)):
                        self.runner().gpn()
                    sleep.assert_not_called()


if __name__ == "__main__":
    unittest.main()
