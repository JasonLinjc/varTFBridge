"""Small deterministic tests; no cluster or private data required."""
import csv
import gzip
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from prepare import orientation, regions, trait, FIELDS


class PreparationTests(unittest.TestCase):
    def test_alleles(self):
        self.assertEqual(orientation("A", "G", "A", "G", .2, .22), 1)
        self.assertEqual(orientation("G", "A", "A", "G", .8, .22), -1)
        self.assertEqual(orientation("T", "C", "A", "G", .2, .22), 1)
        self.assertEqual(orientation("A", "T", "A", "T", .2, .22), 1)
        self.assertIsNone(orientation("A", "T", "A", "T", .5, .51))
        self.assertIsNone(orientation("A", "G", "A", "G", .2, .5))

    def test_regions_preserve_overlapping_context(self):
        rows = [(str(i), 1, pos, "A", "G", .2, .1, .01, 1e-10, 408112, 10)
                for i, pos in enumerate([2_000_000, 3_500_000, 8_000_000])]
        self.assertEqual(regions(rows, 1_000_000),
                         [[1, 1_000_000, 4_500_000], [1, 7_000_000, 9_000_000]])

    def test_raw_beta_and_duplicate_handling(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "reference").mkdir()
            for chrom in range(1, 23):
                with gzip.open(root / "reference" / f"chr{chrom}.tsv.gz", "wt") as out:
                    out.write("rsid\tchrom\tpos19\tpos38\ta1\ta2\tfrequency\n")
                    if chrom == 1:
                        for i in range(1, 5):
                            out.write(f"rs{i}\t1\t{100+i}\t{200+i}\tA\tG\t0.2\n")
            traits = root / "traits.tsv"
            traits.write_text("task_id\ttrait\tsource_file\n0\ttest\ttest.gwas_munged.all.sumstats.gz\n")
            header = "SNP CHR BP ALLELE1 ALLELE0 A1FREQ BETA SE P_BOLT_LMM INFO N".split()
            rows = [["rs1", 1, 101, "G", "A", .8, .2, .02, 1e-12, .99, 563085],
                    ["rs2", 1, 102, "A", "G", .2, .3, .03, 1e-12, .99, 563085],
                    ["rs2", 1, 102, "A", "G", .2, .3, .03, 1e-12, .99, 563085],
                    ["rs3", 1, 103, "A", "G", .2, .3, .03, 1e-12, .99, 563085],
                    ["rs3", 1, 103, "A", "G", .2, .4, .03, 1e-12, .99, 563085],
                    ["rs4", 1, 104, "A", "C", .2, .3, .03, 1e-12, .99, 563085]]
            with (root / "test.hg19.BOLT.txt").open("w") as out:
                writer = csv.writer(out, delimiter="\t")
                writer.writerow(header)
                writer.writerows(rows)
            trait(SimpleNamespace(root=root, traits=traits, task_id=0,
                                  source_root=root, flank=1_000_000))
            with gzip.open(root / "harmonized/test.tsv.gz", "rt") as handle:
                result = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([r["rsid"] for r in result], ["rs1", "rs2"])
            self.assertEqual(float(result[0]["beta"]), -.2)
            self.assertEqual(float(result[0]["source_beta"]), .2)
            self.assertEqual(result[0]["n"], "408112")
            self.assertEqual(result[0]["source_n"], "563085")
            qc = json.loads((root / "qc/test.json").read_text())["counts"]
            self.assertEqual(qc["conflicting_ids_excluded"], 1)


if __name__ == "__main__":
    unittest.main()
