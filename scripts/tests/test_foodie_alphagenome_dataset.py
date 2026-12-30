from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np


SCRIPTS_DIR = Path(__file__).resolve().parents[1]
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from foodie_alphagenome_dataset import (  # noqa: E402
    FoodieTrack,
    FoodieTrackIndex,
    discover_track_pairs,
    merge_intervals,
)
from prepare_foodie_alphagenome_pytorch import collect_windows  # noqa: E402


class FoodieDatasetTest(unittest.TestCase):
    def test_discover_track_pairs_requires_matching_files(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            footprints = root / "footprints"
            ndr = root / "NDR"
            footprints.mkdir()
            ndr.mkdir()
            (footprints / "K562_NDR_Called_Footprints.bed").write_text(
                "Chrom\tStart\tEnd\nchr1\t10\t20\n"
            )
            (ndr / "K562_NDR.bed").write_text(
                "#chrom\tstart\tend\nchr1\t0\t100\n"
            )
            pairs = discover_track_pairs(footprints, ndr)
            self.assertEqual([record[0] for record in pairs], ["K562"])
            with self.assertRaises(FileNotFoundError):
                discover_track_pairs(footprints, ndr, ["GM12878"])

    def test_merge_intervals_preserves_adjacent_boundaries(self):
        merged = merge_intervals([(10, 20), (15, 25), (25, 30)])
        np.testing.assert_array_equal(merged, np.asarray([[10, 25], [25, 30]]))

    def test_positive_footprint_forces_boundary_bin_into_mask(self):
        track = FoodieTrack(
            cell="K562",
            ndrs={"chr1": np.asarray([[16, 64], [240, 256]], dtype=np.int64)},
            footprints={"chr1": np.asarray([[248, 252]], dtype=np.int64)},
        )
        targets, masks = FoodieTrackIndex([track]).rasterize(
            "chr1", 0, 256, bin_size=128, min_ndr_overlap_bp=32
        )
        np.testing.assert_array_equal(targets[:, 0], np.asarray([0.0, 1.0]))
        # Bin 1 has only 16 bp of NDR, but its positive call remains eligible.
        np.testing.assert_array_equal(masks[:, 0], np.asarray([1.0, 1.0]))

    def test_collect_windows_emits_only_full_aligned_windows(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            footprint = root / "K562_NDR_Called_Footprints.bed"
            ndr = root / "K562_NDR.bed"
            footprint.write_text("Chrom\tStart\tEnd\n")
            ndr.write_text(
                "#chrom\tstart\tend\n"
                "chr1\t250\t270\n"
                "chr1\t900\t950\n"
            )
            windows = collect_windows(
                [("K562", footprint, ndr)], {"chr1": 1_000}, sequence_length=256
            )
            self.assertEqual(
                windows,
                {("chr1", 0, 256), ("chr1", 256, 512)},
            )


if __name__ == "__main__":
    unittest.main()
