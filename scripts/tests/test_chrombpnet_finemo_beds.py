import unittest

from scripts.prepare_chrombpnet_finemo_beds import union


class UnionTests(unittest.TestCase):
    def test_nested_bookended_and_different_chromosomes(self):
        self.assertEqual(union([('chr2', 1, 3), ('chr1', 8, 12),
                                ('chr1', 2, 9), ('chr1', 3, 4), ('chr1', 12, 15)]),
                         [['chr1', 2, 15], ['chr2', 1, 3]])

    def test_disjoint_and_duplicates(self):
        self.assertEqual(union([('chr1', 1, 2), ('chr1', 4, 6), ('chr1', 1, 2)]),
                         [['chr1', 1, 2], ['chr1', 4, 6]])


if __name__ == '__main__':
    unittest.main()
