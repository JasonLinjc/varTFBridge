import json
from pathlib import Path
import tempfile
import unittest
from contextlib import redirect_stdout
import io

import pandas as pd

from compare import main


class ComparisonTests(unittest.TestCase):
    def test_coordinate_only_change_and_unmapped_flag(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for directory in ['status', 'qc', 'results', 'references/hg38']:
                (root / directory).mkdir(parents=True)
            pd.DataFrame({'Index': [0, 1], 'PhysPos': [200, 0]}).to_csv(
                root / 'references/hg38/snp.info', sep='\t', index=False)
            for build, positions in [('hg19', [100, 150]), ('hg38', [200, 0])]:
                table = pd.DataFrame(dict(Index=[1, 2], Name=['rs1', 'rs2'],
                    A1=['A', 'C'], A2=['G', 'T'], PIP=[.95, .01],
                    A1Effect=[.2, .001], GelmanRubin_R=[1.01, 1.02], Position=positions))
                table.to_csv(root / f'results/MCH_{build}.snpRes', sep='\t', index=False)
                (root / f'status/{build}.complete').write_text('complete\n')
                (root / f'results/MCH_{build}.parRes').write_text('test parameters\n')
                (root / f'results/MCH_{build}.lcsRes').write_text('test credible sets\n')
            with redirect_stdout(io.StringIO()):
                main(root)
            result = json.loads((root / 'qc/paired_comparison.json').read_text())
            self.assertEqual(result['matched_rows'], 2)
            self.assertEqual(result['both_high_pip'], 1)
            self.assertEqual(result['max_abs_pip_difference'], 0)
            self.assertEqual(result['hg38_output_position_mismatches'], 0)
            self.assertEqual(result['hg38_unmapped_output_rows'], 1)
            self.assertFalse(result['technical_checks']['all_rows_coordinate_ready'])
            self.assertTrue(result['technical_checks']['reported_pips_identical'])
            (root / 'run_metadata').mkdir()
            (root / 'run_metadata/submission.json').write_text(json.dumps({
                'hg19_threads': 32, 'hg38_threads': 64}))
            with redirect_stdout(io.StringIO()):
                main(root)
            result = json.loads((root / 'qc/paired_comparison.json').read_text())
            self.assertEqual(result['execution_threads'], {'hg19': 32, 'hg38': 64})
            self.assertIn('not a strictly thread-matched', result['interpretation'])


if __name__ == '__main__':
    unittest.main()
