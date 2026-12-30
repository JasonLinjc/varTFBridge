import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'blood_regenie_mch_paired'))
from prepare import check_strand_controls

spec = importlib.util.spec_from_file_location('panel_submit', HERE / 'submit.py')
submit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(submit)
spec2 = importlib.util.spec_from_file_location('panel_postfit', HERE / 'postfit.py')
postfit = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(postfit)
spec3 = importlib.util.spec_from_file_location('panel_wait_source', HERE / 'wait_source.py')
wait_source = importlib.util.module_from_spec(spec3)
spec3.loader.exec_module(wait_source)


class PanelTests(unittest.TestCase):
    def test_source_gate_rejects_partial_or_wrong_content(self):
        import hashlib
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'source.txt'
            path.write_text('abc')
            digest = hashlib.sha256(b'abc').hexdigest()
            wait_source.wait_source(path, 3, digest, timeout=0)
            with self.assertRaises(TimeoutError):
                wait_source.wait_source(path, 4, digest, timeout=0)
            with self.assertRaises(ValueError):
                wait_source.wait_source(path, 3, '0' * 64, timeout=0)

    def test_manifest_covers_13_unique_non_mch_traits(self):
        rows = submit.read_manifest(HERE / 'traits.tsv')
        self.assertEqual(len(rows), 13)
        self.assertNotIn('MCH', {r['trait'] for r in rows})

    def test_controls_use_trait_beta_even_when_negative(self):
        controls, raw = {}, {}
        for snp in ['rs568860845', 'rs564119173']:
            controls[snp] = [snp, 'T', 'A', '.002', '-.71', '.02', '.1', '400000']
            raw[snp] = dict(ALLELE1='A', ALLELE0='T', A1FREQ='.002', BETA='-.71')
        check_strand_controls(controls, raw)
        controls['rs568860845'][4] = '.71'
        with self.assertRaises(ValueError):
            check_strand_controls(controls, raw)

    def test_missing_control_fails_closed(self):
        with self.assertRaises(ValueError):
            check_strand_controls({}, {})

    def test_manifest_rejects_duplicate_traits(self):
        text = (HERE / 'traits.tsv').read_text().replace('RP\treticulocyte_percentage', 'RC\treticulocyte_percentage')
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'traits.tsv'
            path.write_text(text)
            with self.assertRaises(ValueError):
                submit.read_manifest(path)

    def test_postfit_forward_export_and_convergence_flags(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for directory in ['results', 'qc', 'status']:
                (root / directory).mkdir()
            pd.DataFrame(dict(Name=['rs1', 'rs2'], Position=[123, 0], A1=['T', 'A'],
                              A2=['A', 'AT'], A1Effect=[-.5, 0.], SE=[.1, 0.], PIP=[.95, 0.],
                              GelmanRubin_R=[1.3, 0.])).to_csv(root / 'results/MCV_hg38.snpRes', sep='\t', index=False)
            pd.DataFrame(dict(ID=['rs1', 'rs2'], PhysPos=[123, 0], Block=[370, 618],
                              strand=[-1, 0], mapping_status=['resolved', 'unresolved_chain'])).to_csv(
                                  root / 'qc/reference_orientation.tsv.gz', sep='\t', index=False)
            (root / 'results/MCV_hg38.skepticalSNPs').write_text('2 rs2\n')
            (root / 'results/MCV_hg38.parRes').write_text('Parameter Mean SD GelmanRubin_R\nhsq 0.4 0.01 1.3\n')
            (root / 'results/MCV_hg38.lcsRes').write_text('test summary\n')
            with patch.object(postfit, 'EXPECTED_ROWS', 2):
                postfit.main(root, 'MCV')
            result = pd.read_csv(root / 'results/MCV_hg38.forward.snpRes.gz', sep='\t')
            self.assertEqual(result.A1.tolist(), ['A'])
            self.assertEqual(result.A1Effect.tolist(), [-.5])
            import json
            report = json.loads((root / 'qc/postfit.json').read_text())
            self.assertEqual(report['counts']['high_pip_rhat_flagged'], 1)
            self.assertEqual(report['counts']['unresolved_rows_excluded'], 1)
            self.assertEqual(report['parameters_requiring_review'], ['hsq'])
            self.assertEqual(report['target_blocks']['618']['skeptical'], 1)


if __name__ == '__main__':
    unittest.main()
