"""Synthetic tests only: do not produce scientific results from project data."""

import csv
import gzip
import importlib.util
from pathlib import Path
import tempfile
import unittest


MODULE = Path(__file__).resolve().parents[1] / "build_foodie_regulon_scaffold.py"
SPEC = importlib.util.spec_from_file_location("foodie_scaffold", MODULE)
scaffold = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(scaffold)


def link(start=10, end=20, gene="ENSG000001", cell="K562"):
    return {"#chr": "chr1", "start": str(start), "end": str(end),
            "TargetGeneEnsemblID": gene, "TargetGene": "GENE",
            "TargetGeneTSS": "100", "CellType": cell, "Score": "0.7",
            "class": "intergenic"}


def write_tsv(path, rows):
    with open(path, "w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


class ScaffoldTests(unittest.TestCase):
    def test_half_open_boundaries(self):
        index = scaffold.LinkIndex([link()], "K562")
        self.assertEqual(list(index.overlap("chr1", 20, 30)), [])
        self.assertEqual(list(index.overlap("chr1", 0, 10)), [])
        self.assertEqual(list(index.overlap("chr1", 19, 21))[0][1], 1)

    def test_nested_intervals_not_lost(self):
        index = scaffold.LinkIndex([link(0, 100), link(10, 15)], "K562")
        self.assertEqual(len(list(index.overlap("chr1", 30, 40))), 1)

    def test_duplicate_links_and_conflicts(self):
        index = scaffold.LinkIndex([link(), link()], "K562")
        self.assertEqual(len(list(index.overlap("chr1", 12, 13))), 1)
        other = link()
        other["Score"] = "0.8"
        with self.assertRaises(ValueError):
            scaffold.LinkIndex([link(), other], "K562")

    def test_wrong_cell_and_invalid_score(self):
        with self.assertRaises(ValueError):
            scaffold.LinkIndex([link(cell="HepG2")], "K562")
        for score in ["NaN", "inf", "-1", "1.1"]:
            other = link()
            other["Score"] = score
            with self.assertRaises(ValueError):
                scaffold.LinkIndex([other], "K562")

    def test_complex_and_unresolved_symbols(self):
        values = {"ENSG1": 2, "ENSG2": 0}
        symbols = {"GATA1": {"ENSG1"}, "TAL1": {"ENSG2"}}
        self.assertEqual(scaffold.tf_expression("GATA1::TAL1", values, symbols),
                         (0, "complex_min_component_tpm"))
        self.assertEqual(scaffold.tf_expression("gata1", values, symbols),
                         ("", "unmapped_symbol"))
        symbols["AMBIGUOUS"] = {"ENSG1", "ENSG2"}
        self.assertEqual(scaffold.tf_expression("AMBIGUOUS", values, symbols),
                         ("", "ambiguous_symbol"))

    def test_transcript_aggregation_and_duplicate(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "expression.tsv"
            rows = [
                {"gene_id": "ENSG1.2", "gene_name": "TF1",
                 "transcript_id": "ENST1", "tpm": "2"},
                {"gene_id": "ENSG1.2", "gene_name": "TF1",
                 "transcript_id": "ENST2", "tpm": "3"},
            ]
            write_tsv(path, rows + [rows[0]])
            self.assertEqual(scaffold.load_expression(path)[0], {"ENSG1": 5})
            conflict = dict(rows[0], tpm="4")
            write_tsv(path, rows + [conflict])
            with self.assertRaises(ValueError):
                scaffold.load_expression(path)

    def test_known_controls_are_audited_not_genes(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "expression.tsv"
            rows = [
                {"gene_id": "ENSG1", "gene_name": "TF1",
                 "transcript_id": "ENST1", "tpm": "2"},
                {"gene_id": "", "gene_name": "",
                 "transcript_id": "ERCC-00002", "tpm": "3"},
                {"gene_id": "", "gene_name": "",
                 "transcript_id": "phiX174", "tpm": "4"},
            ]
            write_tsv(path, rows)
            audit = {}
            totals, _ = scaffold.load_expression(path, audit)
            self.assertEqual(totals, {"ENSG1": 2})
            self.assertEqual(len(audit["excluded_control_transcripts"]), 2)
            self.assertFalse(audit["tpm_renormalized_after_control_exclusion"])
            write_tsv(path, rows + [
                {"gene_id": "", "gene_name": "",
                 "transcript_id": "unexpected_unmapped", "tpm": "1"},
            ])
            with self.assertRaises(ValueError):
                scaffold.load_expression(path)

    def test_end_to_end_preserves_missing_and_ambiguity(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fp = {"footprint_id": "f1", "Chrom": "chr1", "Start": "12",
                  "End": "15", "candidate_TFs": "TF1;TF2",
                  "n_candidate_TFs": "2",
                  "motif_assignment_status": "ambiguous_TF_family"}
            no_motif = dict(fp, footprint_id="f2", Start="15", End="17",
                            candidate_TFs="", n_candidate_TFs="0",
                            motif_assignment_status="no_significant_motif")
            no_link = dict(fp, footprint_id="f3", Start="30", End="35")
            write_tsv(root / "fp.tsv", [fp, no_motif, no_link])
            write_tsv(root / "links.tsv", [link()])
            write_tsv(root / "rna.tsv", [
                {"gene_id": "ENSG000001.2", "gene_name": "TF1",
                 "transcript_id": "ENST1", "tpm": "0"}
            ])
            result = scaffold.build(root / "fp.tsv", root / "links.tsv",
                                    root / "rna.tsv", root / "out", "K562")
            self.assertEqual(result["counts"]["footprints"], 3)
            self.assertEqual(result["counts"]["candidate_edges"], 2)
            self.assertEqual(result["candidate_programs"], 2)
            with gzip.open(root / "out/candidate_edges.tsv.gz", "rt") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(rows[0]["tf_expression_tpm"], "0.0")
            self.assertEqual(rows[1]["tf_expression_tpm"], "")
            self.assertEqual(len((root / "out/footprint_audit.tsv")
                                 .read_text().splitlines()), 4)
            with self.assertRaises(FileExistsError):
                scaffold.build(root / "fp.tsv", root / "links.tsv",
                               root / "rna.tsv", root / "out", "K562")


if __name__ == "__main__":
    unittest.main()
