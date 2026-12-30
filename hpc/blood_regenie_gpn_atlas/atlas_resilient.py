#!/usr/bin/env python3
"""Adapt SDK TimeoutError to the existing paced Atlas recovery protocol."""

import importlib.util
from pathlib import Path
import sys
import time

import grpc

spec = importlib.util.spec_from_file_location("paced", Path(__file__).with_name("atlas_paced.py"))
paced = importlib.util.module_from_spec(spec)
spec.loader.exec_module(paced)
RETRYABLE = {grpc.StatusCode.DEADLINE_EXCEEDED, grpc.StatusCode.UNAVAILABLE,
             grpc.StatusCode.RESOURCE_EXHAUSTED}


class DeadlineError(grpc.RpcError):
    def code(self):
        return grpc.StatusCode.DEADLINE_EXCEEDED


def retryable(error):
    return isinstance(error, TimeoutError) or (
        isinstance(error, grpc.RpcError) and error.code() in RETRYABLE)


class SDKErrorAdapter:
    def __init__(self, client):
        self.client = client

    def scorer_metadata(self):
        for attempt in range(8):
            try:
                return self.client.scorer_metadata()
            except (TimeoutError, grpc.RpcError) as error:
                if not retryable(error) or attempt == 7:
                    raise
                pause = min(65 * 2**attempt, 600)
                print(f"Atlas metadata temporary failure: retrying in {pause}s", flush=True)
                time.sleep(pause)

    def query_variants(self, *args, **kwargs):
        try:
            return self.client.query_variants(*args, **kwargs)
        except TimeoutError as error:
            # The SDK translates DEADLINE_EXCEEDED into a built-in exception.
            # Restore its code so the existing pacer applies its tested retry.
            raise DeadlineError() from error


def main():
    factory = paced.annotation.atlas_client
    paced.annotation.atlas_client = lambda args: SDKErrorAdapter(factory(args))
    try:
        paced.main()
    except (TimeoutError, grpc.RpcError) as error:
        if not retryable(error):
            raise
        print("Atlas transient retries exhausted; supervisor may resume saved batches", flush=True)
        sys.exit(75)


if __name__ == "__main__":
    main()
