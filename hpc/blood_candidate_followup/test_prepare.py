"""Small input-QC and allele-orientation regression checks."""

import unittest
import json
import tempfile
from pathlib import Path
from types import SimpleNamespace
from prepare import orientation, rejection, frequency_orientation, prepare_trait, write_tsv, read_tsv


class PreparationTests(unittest.TestCase):
    def setUp(self):
        self.row = dict(CHR="17", BP="78187151", A1FREQ="0.01285",
                        BETA="-0.111", SE="0.01", INFO="0.99", P_BOLT_LMM="0",
                        ALLELE1="T", ALLELE0="C")

    def test_harmonization_sign(self):
        self.assertEqual(orientation("T", "C", "T", "C"), 1)
        self.assertEqual(orientation("T", "C", "C", "T"), -1)
        self.assertEqual(orientation("T", "C", "A", "G"), 1)
        self.assertEqual(orientation("T", "C", "G", "A"), -1)
        self.assertIsNone(orientation("T", "C", "A", "C"))

    def test_underflow_p_preserves_valid_beta_se(self):
        self.assertEqual(rejection(self.row), "")
        self.assertEqual(float(self.row["BETA"])/float(self.row["SE"]), -11.1)

    def test_numeric_and_allele_qc(self):
        self.assertEqual(rejection(dict(self.row, BETA="nan")), "invalid_numeric")
        self.assertEqual(rejection(dict(self.row, SE="0")), "invalid_numeric")
        self.assertEqual(rejection(dict(self.row, A1FREQ="0.01")), "maf_le_0.01")
        self.assertEqual(rejection(dict(self.row, ALLELE0="A")), "palindromic")
        self.assertEqual(rejection(dict(self.row, CHR="6", BP="30000000")), "mhc_hg19")

    def test_frequency_resolved_palindromes(self):
        self.assertEqual(frequency_orientation("A", "T", "A", "T", 0.1, 0.11), 1)
        self.assertEqual(frequency_orientation("A", "T", "A", "T", 0.9, 0.11), -1)
        self.assertIsNone(frequency_orientation("A", "T", "A", "T", 0.48, 0.49))
        self.assertIsNone(frequency_orientation("A", "G", "A", "G", 0.1, 0.4))

    def test_raw_to_locus_integration(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / "source.tsv"
            trait, locus_id = "mean_corpuscular_hemoglobin", "test_locus"
            loci = [dict(trait=trait, locus_id=locus_id, chrom=17, start=1000,
                         end=2000, lead_variant="rs0", lead_position=1000)]
            meta = root / "run_metadata"
            meta.mkdir()
            (meta / "targets.json").write_text(json.dumps(dict(loci=loci, targets={"rs0":{}})))
            write_tsv(meta / "traits_29.tsv", [dict(task_id=0, trait=trait, source_file=str(source))],
                      ["task_id", "trait", "source_file"])
            refs, rows = [], []
            for i in range(50):
                refs.append(dict(rsid=f"rs{i}", chrom=17, position=1000+i, hg19_position=900+i,
                                 ld_a1="C", ld_a2="T", ld_order=i, locus_ids=locus_id,
                                 ld_oriented_eigen_freq=0.98715))
                rows.append(dict(self.row, SNP=f"rs{i}", BP=str(900+i), N="563085", R2="0", GENPOS="0"))
            write_tsv(meta / "locus_reference.tsv", refs, list(refs[0]))
            write_tsv(source, rows, list(rows[0]))
            prepare_trait(SimpleNamespace(output_root=root, task_id=0, analysis_n=408112, min_ma_rows=1))
            result = read_tsv(root / "loci" / locus_id / "summary.raw.tsv")
            self.assertEqual(len(result), 50)
            self.assertEqual(result[0]["position"], "1000")
            self.assertEqual(float(result[0]["beta"]), 0.111)
            self.assertEqual(float(result[0]["z"]), 11.1)
            self.assertEqual(result[0]["source_n"], "563085")
            self.assertEqual(result[0]["n"], "408112")
            self.assertEqual(read_tsv(root / "candidate_audit" / f"{trait}.tsv")[0]["locus_input_qc"], "retained")


if __name__ == "__main__":
    unittest.main()
