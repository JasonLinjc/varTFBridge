#!/usr/bin/env python3
"""Pace precomputed Atlas requests and back off when its quota is exhausted."""

import argparse
import importlib.util
from pathlib import Path
import time

import anndata
import grpc

REPO = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("annotation", REPO / "scripts/annotate_regenie_gpn_atlas.py")
annotation = importlib.util.module_from_spec(spec)
spec.loader.exec_module(annotation)


class PacedClient:
    def __init__(self, client, requests_per_second):
        self.client = client
        self.rate = requests_per_second

    def scorer_metadata(self):
        return self.client.scorer_metadata()

    def query_variants(self, variants, **kwargs):
        groups = {}
        for start in range(0, len(variants), 50):
            batch = variants[start:start + 50]
            for attempt in range(6):
                began = time.monotonic()
                try:
                    response = self.client.query_variants(batch, **kwargs)
                    break
                except grpc.RpcError as error:
                    if error.code() == grpc.StatusCode.RESOURCE_EXHAUSTED:
                        self.rate = max(1.0, self.rate / 2)
                    elif error.code() not in {grpc.StatusCode.UNAVAILABLE, grpc.StatusCode.DEADLINE_EXCEEDED}:
                        raise
                    if attempt == 5:
                        raise
                    pause = min(65 * 2**attempt, 600)
                    print(f"Atlas {error.code().name}: waiting {pause}s; pacing {self.rate:g} variants/s", flush=True)
                    time.sleep(pause)
            for scorer, data in response.items():
                groups.setdefault(scorer, []).append(data)
            time.sleep(max(0, len(batch) / self.rate - (time.monotonic() - began)))
        return {
            scorer: anndata.concat(parts, axis=0, join="outer", merge="same",
                                   uns_merge="same", index_unique="-")
            for scorer, parts in groups.items()
        }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--variants", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--api-key-file", required=True)
    p.add_argument("--scorers", nargs="+", required=True)
    p.add_argument("--batch-size", type=int, default=1000)
    p.add_argument("--workers", type=int, default=10)
    p.add_argument("--requests-per-second", type=float, default=12)
    args = p.parse_args()
    if min(args.batch_size, args.workers, args.requests_per_second) <= 0:
        p.error("Batch size, workers and request rate must be positive")
    args.ontology = None
    args.api_key_env = "ALPHAGENOME_API_KEY"
    args.connect_timeout = 30
    factory = annotation.atlas_client
    annotation.atlas_client = lambda a: PacedClient(factory(a), args.requests_per_second)
    annotation.atlas(args)


if __name__ == "__main__":
    main()
