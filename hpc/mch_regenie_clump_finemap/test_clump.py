import unittest
import pandas as pd
from clump_mch import clump_regions


class ClumpTests(unittest.TestCase):
    def setUp(self):
        self.data = pd.DataFrame({'rsid': ['a', 'b', 'c', 'd'],
                                  'position': [1000000, 1800000, 2000000, 6000000]})

    def test_spans_merge_and_restore_all_variants(self):
        clumps = pd.DataFrame({'SNP': ['a', 'c', 'd'], 'SP2': ['b(1)', 'NONE', 'NONE']})
        regions = clump_regions(clumps, self.data, 1)
        self.assertEqual(regions[['start', 'end']].values.tolist(),
                         [[500000, 2500000], [5500000, 6500000]])
        # b remains even when it is not itself a lead SNP.
        self.assertEqual(len(self.data.loc[self.data.position.between(500000, 2500000)]), 3)

    def test_empty(self):
        self.assertTrue(clump_regions(pd.DataFrame(columns=['SNP', 'SP2']), self.data, 1).empty)

    def test_unknown_and_duplicate_fail_closed(self):
        with self.assertRaises(ValueError):
            clump_regions(pd.DataFrame({'SNP': ['x'], 'SP2': ['NONE']}), self.data, 1)
        with self.assertRaises(ValueError):
            clump_regions(pd.DataFrame(columns=['SNP', 'SP2']),
                          pd.concat([self.data, self.data]), 1)


if __name__ == '__main__':
    unittest.main()
