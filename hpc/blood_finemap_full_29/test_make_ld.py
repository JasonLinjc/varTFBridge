import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from make_ld import decode, make_ld


class MeanImputedLDTests(unittest.TestCase):
    def test_official_bed_example(self):
        np.testing.assert_allclose(decode(bytes([0xdc, 0x0f]), 6),
                                   [2, 0, np.nan, 0, 0, 0], equal_nan=True)
        np.testing.assert_allclose(decode(bytes([0xe7, 0x0f]), 6),
                                   [0, np.nan, 1, 0, 0, 0], equal_nan=True)
        np.testing.assert_allclose(decode(bytes([0x6b, 0x01]), 6),
                                   [0, 1, 1, np.nan, np.nan, 2], equal_nan=True)

    def test_gram_matches_mean_imputed_correlation(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "toy"
            Path(str(p)+".fam").write_text("".join(f"f{i} s{i} 0 0 1 -9\n" for i in range(6)))
            Path(str(p)+".bim").write_text("1 s1 0 1 A G\n1 s2 0 2 A G\n1 s3 0 3 A G\n")
            Path(str(p)+".bed").write_bytes(bytes([0x6c, 0x1b, 1, 0xdc, 0x0f, 0xe7, 0x0f, 0x6b, 0x01]))
            extract = Path(tmp) / "ids"
            extract.write_text("s3\ns1\ns2\n")
            out = Path(tmp) / "ld"
            make_ld(p, extract, out, maf=0, geno=.5)
            X = np.array([[2, 0, np.nan, 0, 0, 0], [0, np.nan, 1, 0, 0, 0],
                          [0, 1, 1, np.nan, np.nan, 2]])
            for row in X:
                row[np.isnan(row)] = np.nanmean(row)
            actual = np.loadtxt(str(out)+".ld")
            np.testing.assert_allclose(actual, np.corrcoef(X), atol=1e-14)
            self.assertGreaterEqual(np.linalg.eigvalsh(actual)[0], -1e-12)
            self.assertLessEqual(np.max(np.abs(actual)), 1)
            self.assertEqual(Path(str(out)+".snplist").read_text(), "s1\ns2\ns3\n")
            self.assertEqual(json.loads(Path(str(out)+".log").read_text())["n"], 6)


if __name__ == "__main__":
    unittest.main()
