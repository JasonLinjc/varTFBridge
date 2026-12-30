import tempfile
import unittest
from pathlib import Path

import pandas as pd

from integrate_finemap_gctb import overlaps, footprint_index, unordered_key


class IntegrationTests(unittest.TestCase):
    def test_order_not_strand_guessing(self):
        keys = unordered_key(pd.Series(['chr1','1','1']), pd.Series([10,10,10]),
                             pd.Series(['A','G','T']), pd.Series(['G','A','C']))
        self.assertEqual(keys[0], keys[1])
        self.assertNotEqual(keys[0], keys[2])

    def test_half_open_and_nested_intervals(self):
        with tempfile.TemporaryDirectory() as temp:
            bed = Path(temp) / 'fp.bed'
            bed.write_text('chr1\t10\t20\ta\nchr1\t12\t14\tb\nchr1\t20\t25\tc\n')
            index = footprint_index(bed)
            self.assertEqual(overlaps(index, '1', 9, 10), '')
            self.assertEqual(overlaps(index, '1', 10, 11), 'a')
            self.assertEqual(overlaps(index, '1', 12, 13), 'a;b')
            self.assertEqual(overlaps(index, '1', 19, 21), 'a;c')
            self.assertEqual(overlaps(index, '1', 25, 26), '')


if __name__ == '__main__':
    unittest.main()
