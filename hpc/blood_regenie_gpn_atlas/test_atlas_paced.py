"""Verify rate-limit recovery and retention of scores, keys and track metadata."""

import importlib.util
from pathlib import Path
import unittest
from unittest.mock import patch

import anndata
import grpc
import numpy as np
import pandas as pd

path = Path(__file__).with_name("atlas_paced.py")
spec = importlib.util.spec_from_file_location("paced", path)
paced = importlib.util.module_from_spec(spec)
spec.loader.exec_module(paced)


class QuotaError(grpc.RpcError):
    def code(self):
        return grpc.StatusCode.RESOURCE_EXHAUSTED


class FakeClient:
    def __init__(self):
        self.once = True

    def query_variants(self, variants, **kwargs):
        if self.once:
            self.once = False
            raise QuotaError()
        n = len(variants)
        data = anndata.AnnData(
            X=np.array([[v, np.nan] for v in variants]),
            obs=pd.DataFrame({"variant": variants}, index=[str(i) for i in range(n)]),
            var=pd.DataFrame({"feature": ["a", "b"]}, index=["0", "1"]),
            layers={"quantiles": np.ones((n, 2)) * 0.5},
        )
        return {"scorer": data}


class PacerTests(unittest.TestCase):
    def test_quota_backoff_keeps_all_variants_and_metadata(self):
        client = paced.PacedClient(FakeClient(), requests_per_second=12)
        with patch.object(paced.time, "sleep") as sleep:
            data = client.query_variants(list(range(53)))["scorer"]
        self.assertEqual(client.rate, 6)
        self.assertIn(((65,), {}), sleep.call_args_list)
        self.assertEqual(data.obs.variant.to_list(), list(range(53)))
        self.assertEqual(data.var.feature.to_list(), ["a", "b"])
        np.testing.assert_array_equal(data.X[:, 0], np.arange(53))
        self.assertTrue(np.isnan(data.X[:, 1]).all())
        self.assertTrue((data.layers["quantiles"] == 0.5).all())


if __name__ == "__main__":
    unittest.main()
