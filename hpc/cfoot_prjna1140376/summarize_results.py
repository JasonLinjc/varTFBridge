#!/usr/bin/env python3
"""Print compact aggregate statistics for the PRJNA1140376 FootTrack run."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


MARKER_TFS = {
    "CEBPA",
    "CEBPB",
    "FOXA1",
    "FOXA2",
    "GATA1",
    "GATA2",
    "HNF4A",
    "HNF4G",
    "KLF1",
    "MAX",
    "MYC",
    "NFE2",
    "TAL1",
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-root", type=Path, required=True)
    args = parser.parse_args()

    qc_path = args.work_root / "results" / "merged" / "FootTrack_merge_qc.json"
    print("QC\t" + json.dumps(json.loads(qc_path.read_text()), sort_keys=True))

    for cell in ("HepG2", "K562"):
        path = args.work_root / "results" / cell / "bindetect" / f"{cell}_results.txt"
        table = pd.read_csv(path, sep="\t")
        bound_columns = [column for column in table if column.endswith("_bound")]
        score_columns = [column for column in table if column.endswith("_mean_score")]
        table["avg_bound"] = table[bound_columns].mean(axis=1)
        table["avg_score"] = table[score_columns].mean(axis=1)

        print(f"CELL\t{cell}\tmotifs={len(table)}")
        totals = "\t".join(
            f"{column}={int(table[column].sum())}" for column in bound_columns
        )
        print(f"TOTAL_BOUND\t{cell}\t{totals}")
        print(
            f"REPLICATE_COR\t{cell}"
            f"\tbound_pearson={table[bound_columns[0]].corr(table[bound_columns[1]]):.4f}"
            f"\tbound_spearman={table[bound_columns[0]].corr(table[bound_columns[1]], method='spearman'):.4f}"
            f"\tscore_pearson={table[score_columns[0]].corr(table[score_columns[1]]):.4f}"
        )

        for _, row in table.nlargest(12, "avg_bound").iterrows():
            print(
                f"TOP\t{cell}\t{row['name']}\t{row['motif_id']}"
                f"\t{int(row[bound_columns[0]])}\t{int(row[bound_columns[1]])}"
                f"\t{row['avg_score']:.4f}"
            )

        marker_rows = table[
            table["name"].astype(str).str.upper().isin(MARKER_TFS)
        ].sort_values("avg_bound", ascending=False)
        for _, row in marker_rows.iterrows():
            print(
                f"MARKER\t{cell}\t{row['name']}\t{row['motif_id']}"
                f"\t{int(row[bound_columns[0]])}\t{int(row[bound_columns[1]])}"
                f"\t{row['avg_score']:.4f}"
            )


if __name__ == "__main__":
    main()
