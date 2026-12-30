"""Visualize complete matched FOODIE FPraw/NDRraw S-LDSC estimates."""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd


def main(collection):
    receipt = json.loads((collection / "collection.json").read_text())
    assert receipt["validated"] == 2394 and receipt["paired_completed"] == 1197
    table = pd.read_csv(collection / "footprint_vs_ndr.tsv", sep="\t")
    contrasts = (
        ("FPraw_Enrichment", "FPraw enrichment", 1),
        ("NDRraw_Enrichment", "NDRraw enrichment", 1),
        ("enrichment_difference_FP_minus_NDR", "FPraw − NDRraw", 0),
    )
    cell_order = ["K562", "GM12878", "HepG2"]
    cell_order += sorted(set(table.cell) - set(cell_order))
    with PdfPages(collection / "pancell21_footprint_vs_ndr.pdf") as pdf:
        for panel, expected, label in (("blood29", 29, "Blood traits"), ("biochemical28", 28, "Biochemical traits")):
            subset = table[table.panel.eq(panel)]
            assert len(subset) == expected * 21
            matrices = [subset.pivot(index="trait", columns="cell", values=key)[cell_order] for key, _, _ in contrasts]
            v = np.concatenate([m.to_numpy().ravel() for m in matrices[:2]])
            shared_limit = max(1, np.nanpercentile(np.abs(v-1), 97.5))
            diff_limit = max(1, np.nanpercentile(np.abs(matrices[2].to_numpy()), 97.5))
            fig, axes = plt.subplots(1, 3, sharey=True, figsize=(14.2, 8.9), layout="constrained")
            for i, ((_, title, center), ax, grid) in enumerate(zip(contrasts, axes, matrices)):
                lim = diff_limit if i == 2 else shared_limit
                norm = TwoSlopeNorm(vmin=center-lim, vcenter=center, vmax=center+lim)
                cmap = plt.colormaps["RdBu_r"].copy()
                cmap.set_bad("#dddddd")
                m = ax.imshow(grid, aspect="auto", cmap=cmap, norm=norm)
                ax.set_title(title, fontsize=10)
                ax.set_xticks(range(len(cell_order)), cell_order, rotation=65, ha="right", fontsize=7)
                ax.set_yticks(range(expected), grid.index, fontsize=7)
                fig.colorbar(m, ax=ax, shrink=.69, extend="both")
            fig.suptitle(f"FOODIE PanCell21 · {label}", fontsize=15, fontweight="bold")
            pdf.savefig(fig)
            fig.savefig(collection / f"{panel}_footprint_vs_ndr.png", dpi=160)
            plt.close(fig)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
