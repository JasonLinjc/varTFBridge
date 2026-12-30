import csv
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from prepare_ma import TRAITS, REQUIRED, exclude_reason, prepare


class PrepareTests(unittest.TestCase):
    def setUp(self):
        self.row = dict(SNP="rs_test", CHR="1", BP="1000000", ALLELE1="A",
                        ALLELE0="G", A1FREQ="0.2", BETA="-0.04", SE="0.01",
                        P_BOLT_LMM="0.00006", INFO="0.99", N="563085")

    def test_filter_and_panel(self):
        self.assertEqual(len(TRAITS), 15)
        self.assertEqual(len(set(t[0] for t in TRAITS)), 15)
        self.assertEqual(exclude_reason(self.row), "")
        self.assertEqual(exclude_reason(dict(self.row, BETA="nan")), "invalid_numeric")
        self.assertEqual(exclude_reason(dict(self.row, ALLELE0="T")), "strand_ambiguous")
        self.assertEqual(exclude_reason(dict(self.row, CHR="6", BP="30000000")), "mhc_hg19")

    def test_marginal_effect_preserved(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / "input.tsv"
            with source.open("w") as handle:
                writer = csv.DictWriter(handle, fieldnames=sorted(REQUIRED), delimiter="\t")
                writer.writeheader()
                writer.writerow(self.row)
                writer.writerow(dict(self.row, SNP="rs_duplicate"))
                writer.writerow(dict(self.row, SNP="rs_duplicate", ALLELE1="C", ALLELE0="T"))
            (root / "run_metadata").mkdir()
            (root / "run_metadata" / "traits_15.tsv").write_text(
                f"task_id\ttrait\tsource_file\n0\ttest\t{source}\n")
            prepare(SimpleNamespace(output_root=root, task_id=0, analysis_n=408112, min_rows=1))
            with (root / "input_ma" / "test.gwas.ma").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["b"], "-0.04")
            self.assertEqual(row["se"], "0.01")
            self.assertEqual(row["N"], "408112")
            self.assertEqual((root / "qc" / "test.duplicate_ids.txt").read_text(), "rs_duplicate\n")


if __name__ == "__main__":
    unittest.main()
