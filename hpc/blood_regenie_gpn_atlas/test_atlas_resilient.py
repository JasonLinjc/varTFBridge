"""Regression: the Atlas SDK translates gRPC deadlines into TimeoutError."""
import importlib.util
from pathlib import Path
import unittest
from unittest.mock import patch

import anndata
import numpy as np
import pandas as pd

spec = importlib.util.spec_from_file_location("adapter", Path(__file__).with_name("atlas_resilient.py"))
adapter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(adapter)


class FakeClient:
    def __init__(self):
        self.metadata_attempts = 0
        self.query_attempts = 0

    def scorer_metadata(self):
        self.metadata_attempts += 1
        if self.metadata_attempts == 1:
            raise TimeoutError("Stream removed (Deadline Exceeded)")
        return {"unchanged": ["a", "b"]}

    def query_variants(self, variants, **kwargs):
        self.query_attempts += 1
        if self.query_attempts == 1:
            raise TimeoutError("Stream removed (Deadline Exceeded)")
        return {"s": anndata.AnnData(
            X=np.array([[v, np.nan] for v in variants]),
            obs=pd.DataFrame({"variant": variants}, index=[str(v) for v in variants]),
            var=pd.DataFrame({"feature": ["a", "b"]}, index=["0", "1"]),
        )}


class SDKTimeoutTests(unittest.TestCase):
    def test_sdk_timeout_retries_without_losing_scores_or_metadata(self):
        wrapped = adapter.SDKErrorAdapter(FakeClient())
        paced = adapter.paced.PacedClient(wrapped, 12)
        with patch.object(adapter.time, "sleep"):
            self.assertEqual(paced.scorer_metadata(), {"unchanged": ["a", "b"]})
            data = paced.query_variants(list(range(53)))["s"]
        self.assertEqual(data.obs.variant.tolist(), list(range(53)))
        self.assertEqual(data.var.feature.tolist(), ["a", "b"])
        np.testing.assert_array_equal(data.X[:, 0], np.arange(53))
        self.assertTrue(np.isnan(data.X[:, 1]).all())
        self.assertEqual(paced.rate, 12)

    def test_permission_and_validation_errors_fail_immediately(self):
        wrapped = adapter.SDKErrorAdapter(FakeClient())
        for error in [PermissionError("unauthorized"), ValueError("metadata changed")]:
            with patch.object(wrapped.client, "scorer_metadata", side_effect=error):
                with patch.object(adapter.time, "sleep") as sleep:
                    with self.assertRaises(type(error)):
                        wrapped.scorer_metadata()
                    sleep.assert_not_called()

    def test_exhausted_timeouts_remain_retryable(self):
        wrapped = adapter.SDKErrorAdapter(FakeClient())
        with patch.object(wrapped.client, "query_variants", side_effect=TimeoutError()):
            with self.assertRaises(adapter.DeadlineError) as caught:
                wrapped.query_variants([1])
        self.assertTrue(adapter.retryable(caught.exception))


if __name__ == "__main__":
    unittest.main()
