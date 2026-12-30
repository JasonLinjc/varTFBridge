"""Rate limits should recover while permanent HTTP failures remain visible."""
import importlib.util
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

spec = importlib.util.spec_from_file_location("http_recovery", Path(__file__).with_name("run_erythroid14_recovery_v3.py"))
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class HTTPRecoveryTests(unittest.TestCase):
    def test_http_classification_uses_latest_error_and_exact_resource(self):
        url = 'https://huggingface.co/datasets/songlab/gpn-star-scores/resolve/' + module.priority.base.REVISION + '/data/gpn-star-hg38-v100-200m/llr/llr_chr11.parquet'
        error = subprocess.CalledProcessError(22, ['curl', '-o', 'partial', url])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            log = root / 'download_gpn_V_chr11.log'
            log.write_text('curl: (22) The requested URL returned error: 429\n')
            self.assertEqual(module.download_http_failure(error, root)['http_status'], 429)
            log.write_text(log.read_text() + 'curl: (22) The requested URL returned error: 404\n')
            self.assertIsNone(module.download_http_failure(error, root))

    def test_server_retry_after_can_exceed_default_backoff(self):
        runner = module.HTTPRecoveryRun.__new__(module.HTTPRecoveryRun)
        runner.logs = Path('/unused')
        runner.status = lambda *a, **k: None
        failure = {'url': 'https://example.org/public', 'http_status': 429, 'model': 'V', 'chromosome': '11'}
        error = subprocess.CalledProcessError(22, ['curl'])
        with patch.object(module.parent.RecoveryRun, 'gpn', side_effect=[error, None]) as run:
            with patch.object(module, 'download_http_failure', return_value=failure):
                with patch.object(module, 'server_retry_delay', return_value=7200):
                    with patch.object(module.time, 'sleep') as sleep:
                        runner.gpn()
        self.assertEqual(run.call_count, 2)
        sleep.assert_called_once_with(7200)
        self.assertEqual(module.retry_after_seconds('900'), 900)
        self.assertEqual(module.retry_after_seconds('invalid'), 0)


if __name__ == '__main__':
    unittest.main()
