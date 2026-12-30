"""Small deterministic tests; no cluster or reference data required."""
import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from harmonize_foodie_tf_identity import human_symbol, ortholog, resolve_motif
from project_foodie_three_cell_finemapping import (
    probability, variant_interval, programs_for_hits, new_stat, add,
)
from build_foodie_regulon_scaffold import LinkIndex


class ProjectionTests(unittest.TestCase):
    def test_symbol_precedence_and_ambiguity(self):
        self.assertEqual(human_symbol("NRF1", {"NRF1": "H1"}, {"NRF1": {"H2"}})[0], "H1")
        self.assertEqual(human_symbol("Nrf1", {"NRF1": "H1"}, {})[0], "")
        self.assertEqual(human_symbol("old", {}, {"old": {"H1", "H2"}})[0], "")
        self.assertEqual(human_symbol("old", {}, {"old": {"H1"}})[0], "H1")

    def test_orthology_does_not_pick_max_support(self):
        self.assertEqual(ortholog("X", {"X": {"H1": {"a", "b"}}})[0], "H1")
        self.assertEqual(ortholog("X", {"X": {"H1": {"a"}}})[0], "")
        self.assertEqual(ortholog("X", {"X": {"H1": {"a", "b"}, "H2": {"c"}}})[0], "")

    def test_complex_and_protein_conflict(self):
        genes = {"H1": {"symbol": "A", "ensembl_gene_id": "ENSG1"},
                 "H2": {"symbol": "B", "ensembl_gene_id": "ENSG2"}}
        indices = (genes, {"A": "H1", "B": "H2"}, {}, {"P1": {"H1"}})
        self.assertEqual(resolve_motif("A::B", ["9606"], [], indices, {})["human_program_id"], "H1::H2")
        self.assertEqual(resolve_motif("A::B", ["9606"], ["P1"], indices, {})["human_program_id"], "H1::H2")
        self.assertEqual(resolve_motif("B", ["9606"], ["P1"], indices, {})["identity_status"], "unresolved")

    def test_intervals(self):
        self.assertEqual(variant_interval("1:10:A>G"), ("chr1", 9, 10))
        self.assertEqual(variant_interval("1:10:AC>A"), ("chr1", 9, 11))
        rows = [{"#chr": "chr1", "start": "10", "end": "12", "CellType": "x",
                 "Score": "1", "TargetGeneEnsemblID": "ENSG1", "TargetGeneTSS": "1"}]
        index = LinkIndex(rows, "x")
        self.assertEqual(len(list(index.overlap(*variant_interval("1:10:A>G")))), 0)
        self.assertEqual(len(list(index.overlap(*variant_interval("1:10:AC>A")))), 1)
        self.assertEqual(len(list(index.overlap("chr1", 12, 13))), 0)

    def test_dedup_and_probability(self):
        p = {"genes": {"G1", "G2"}, "labels": {"TF"}, "motifs": {"M1"}, "expressed": True}
        network = {"fp1": {"programs": {"H1": p}}, "fp2": {"programs": {"H1": p}}}
        out = programs_for_hits([{"fid": "fp1"}, {"fid": "fp1"}, {"fid": "fp2"}], network)
        self.assertEqual(len(out), 1)
        self.assertEqual(out["H1"]["genes"], {"G1", "G2"})
        stat = new_stat()
        for _ in out:
            add(stat, .9, "L1")
        self.assertEqual(stat["pip_mass"], .9)
        self.assertEqual(stat["ge09"], 1)
        for value in ("", "nan", "inf", "-.1", "1.1"):
            self.assertIsNone(probability(value))
        self.assertEqual(probability("0"), 0)


if __name__ == "__main__":
    unittest.main()
