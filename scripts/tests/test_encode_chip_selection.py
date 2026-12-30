"""Verify current-portal experiment and peak-file selection policy."""

import unittest

from scripts.build_encode_chip_union import select_files


class EncodeSelectionTests(unittest.TestCase):
    def experiment(self, accession, summary="Homo sapiens K562"):
        return {"accession": accession, "biosample_summary": summary,
                "target": {"label": "GATA1"}}

    def file(self, accession, experiment, date, kind="optimal IDR thresholded peaks"):
        return {"accession": accession, "dataset": f"/experiments/{experiment}/",
                "date_created": date, "output_type": kind, "href": f"/files/{accession}/download"}

    def test_latest_within_preferred_output_type(self):
        records = [self.file("ENCFF1", "EXP1", "2020-01-01"),
                   self.file("ENCFF2", "EXP1", "2026-01-01")]
        other = self.file("ENCFF3", "EXP1", "2026-08-01", "conservative IDR thresholded peaks")
        selected, missing = select_files([self.experiment("EXP1")],
            {"optimal IDR thresholded peaks": records,
             "conservative IDR thresholded peaks": [other]}, "K562")
        self.assertEqual(selected[0]["file_accession"], "ENCFF2")
        self.assertEqual(missing, [])

    def test_modified_samples_are_excluded_and_missing_are_reported(self):
        experiments = [self.experiment("EXP1", "Homo sapiens K562 treated with drug"),
                       self.experiment("EXP2")]
        selected, missing = select_files(experiments,
            {"optimal IDR thresholded peaks": [self.file("ENCFF1", "EXP1", "2026")]}, "K562")
        self.assertEqual(selected, [])
        self.assertEqual([r["accession"] for r in missing], ["EXP2"])

    def test_conservative_fallback(self):
        selected, _ = select_files([self.experiment("EXP1")],
            {"conservative IDR thresholded peaks": [self.file(
                "ENCFF1", "EXP1", "2026", "conservative IDR thresholded peaks")]}, "K562")
        self.assertEqual(selected[0]["output_type"], "conservative IDR thresholded peaks")


if __name__ == "__main__":
    unittest.main()
