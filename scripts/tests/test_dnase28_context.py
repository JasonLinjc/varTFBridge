"""Transcript context uses GTF 1-based closed to BED half-open conversion."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from review_dnase_peak_dual28 import context, parse_bool


class ContextTests(unittest.TestCase):
    def test_crispr_false_strings_are_not_positive(self):
        for value in ("FALSE", "False", False, "0"):
            self.assertFalse(parse_bool(value))
        for value in ("TRUE", "True", True, "1"):
            self.assertTrue(parse_bool(value))
        with self.assertRaises(ValueError):
            parse_bool("")

    def test_gtf_endpoints_and_alternative_coding_overlap(self):
        with tempfile.TemporaryDirectory() as t:
            p = Path(t) / "a.gtf"
            p.write_text('chr1\ttest\tgene\t10\t20\t.\t+\t.\tgene_id "ENSG1.2"; gene_name "ONE";\n'
                         'chr1\ttest\tCDS\t15\t18\t.\t+\t0\tgene_id "ENSG1.2"; gene_name "ONE"; transcript_id "ENST1.3";\n')
            d = context(p, {"1:9:A>C", "1:10:A>C", "1:15:A>C", "1:20:A>C", "1:21:A>C"})
            self.assertEqual(set(d.variant_key), {"1:10:A>C", "1:15:A>C", "1:20:A>C"})
            self.assertEqual(set(d.loc[d.feature.eq("CDS"), "variant_key"]), {"1:15:A>C"})
            self.assertEqual(set(d.gene_name), {"ONE"})


if __name__ == "__main__":
    unittest.main()
