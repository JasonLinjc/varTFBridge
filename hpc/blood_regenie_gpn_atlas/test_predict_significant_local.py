"""Checks for scientific coordinate handling and resumable batch integrity."""
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from predict_significant_local import (LENGTH, atomic_npz, batch_ranges,
                                       interval_start, padded_sequence, validate_batch)
from validate_local_alphagenome import bounds


class ProductionTests(unittest.TestCase):
    def test_exact_shard_coverage(self):
        ranges = [r for s in range(128) for r in batch_ranges(349570, 128, s, 128)]
        np.testing.assert_array_equal(np.concatenate(ranges), np.arange(349570))
        self.assertTrue(all(0 < len(r) <= 128 for r in ranges))

    def test_context_and_masks(self):
        for pos in range(1, 1000):
            start = interval_start(pos)
            self.assertEqual(start % 128, 64)
            offset = pos - 1 - start
            self.assertLess(abs(offset - LENGTH // 2), 65)
            lo, hi = bounds(offset, 1, 501)
            self.assertEqual((lo, hi), (offset - 250, offset + 251))
            self.assertEqual(bounds(offset, 128, 501)[1] - bounds(offset, 128, 501)[0], 4)
            self.assertEqual(bounds(offset, 128, 2001)[1] - bounds(offset, 128, 2001)[0], 16)

    def test_padding_preserves_variant_coordinate(self):
        sequence = "ACGT" * (LENGTH // 2)
        fasta = {"chr1": sequence}
        for pos in [1, 127, 128, 129, LENGTH, len(sequence)]:
            start = interval_start(pos)
            actual = padded_sequence(fasta, "chr1", start)
            self.assertEqual(len(actual), LENGTH)
            self.assertEqual(actual[pos - 1 - start], sequence[pos - 1])
            if start < 0:
                self.assertEqual(actual[: -start], "N" * -start)
            if start + LENGTH > len(sequence):
                pad = start + LENGTH - len(sequence)
                self.assertEqual(actual[-pad:], "N" * pad)

    def test_checkpoint_rejects_wrong_identity_or_rows(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "batch.npz"
            ref = np.array([[0, 1], [10, 100]], dtype=np.float32)
            alt = ref + 2
            atomic_npz(path, indices=np.array([5, 6]), manifest_sha256=np.array("expected"),
                       score=np.log2(1 + alt) - np.log2(1 + ref), ref_sum=ref, alt_sum=alt,
                       seconds=np.array([2., 3.]))
            validate_batch(path, np.array([5, 6]), "expected", 2)
            with self.assertRaises(AssertionError):
                validate_batch(path, np.array([5, 6]), "changed", 2)
            with self.assertRaises(AssertionError):
                validate_batch(path, np.array([6, 5]), "expected", 2)


if __name__ == "__main__":
    unittest.main()
