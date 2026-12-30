import csv
from pathlib import Path
import tempfile
import unittest

from scripts.compare_gm12878_cbp_foodie_ldsc import load, METRICS, TRAITS


class PanelValidationTests(unittest.TestCase):
    def rows(self):
        return [dict(cell='GM12878', annotation='FPraw', trait=t,
                     **{m: '0.5' for m in METRICS}) for t in sorted(TRAITS)]

    def read(self, rows):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / 'test.tsv'
            with path.open('w', newline='') as handle:
                writer = csv.DictWriter(handle, list(rows[0]), delimiter='\t')
                writer.writeheader()
                writer.writerows(rows)
            return load(path, ('FPraw',))

    def test_complete_panel(self):
        self.assertEqual(len(self.read(self.rows())), 29)

    def test_missing_trait(self):
        with self.assertRaisesRegex(ValueError, 'Incomplete'):
            self.read(self.rows()[:-1])

    def test_duplicate_trait(self):
        rows = self.rows()
        with self.assertRaisesRegex(ValueError, 'Duplicate'):
            self.read(rows + rows[:1])

    def test_nonfinite_estimate(self):
        rows = self.rows()
        rows[0]['Enrichment'] = 'nan'
        with self.assertRaisesRegex(ValueError, 'Non-finite'):
            self.read(rows)


if __name__ == '__main__':
    unittest.main()
