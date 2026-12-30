"""Freeze a K562 TF panel using assay metadata and human motif identity."""
import csv
import hashlib
from pathlib import Path
import re
import shutil
import sys

ROOT = Path(__file__).resolve().parents[2]
CHIP = ROOT / "data/TF_ChIP/ENCODE_K562_TF_ChIP_current_20260907_GRCh38"
IDENTITY = ROOT / "reports/foodie_three_cell_projection_20261021/motif_identity.tsv"
MEME = ROOT / "data/JASPAR_MEME/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt"
PRIORITY = {"optimal IDR thresholded peaks": 0, "conservative IDR thresholded peaks": 1,
            "IDR thresholded peaks": 2}


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main(stage):
    stage.mkdir()
    (stage / "peaks").mkdir()
    blocks = re.split(r"(?m)(?=^MOTIF )", MEME.read_text())
    profile_ids = {block.split()[1] for block in blocks[1:]}
    motifs = {}
    for row in rows(IDENTITY):
        tf, motif, gene = row["human_tf_symbols"], row["motif_id"], row["human_ensembl_ids"]
        if row["identity_status"] != "resolved" or "9606" not in re.split(r"[;,| ]+", row["tax_ids"]):
            continue
        if not re.fullmatch(r"[A-Z0-9-]+", tf) or not re.fullmatch(r"ENSG[0-9]+", gene) or motif not in profile_ids:
            continue
        motifs.setdefault(tf, []).append((motif, gene, row["tf_motif_label"]))
    assays = {}
    for row in rows(CHIP / "manifest.tsv"):
        if row["biosample_summary"] != "Homo sapiens K562" or row["output_type"] not in PRIORITY:
            continue
        if len(set(row["biological_replicates"].split(","))) < 2:
            continue
        assays.setdefault(row["target"], []).append(row)
    selection = []
    for tf in sorted(motifs.keys() & assays.keys()):
        eligible = motifs[tf]
        if len({g for _, g, _ in eligible}) != 1:
            continue
        # Prefer a profile with an exact symbol label, then use the stable profile ID.
        motif, gene, label = min(eligible, key=lambda x: (x[2].upper() != tf, x[0]))
        assay = min(assays[tf], key=lambda r: (PRIORITY[r["output_type"]], r["experiment"], r["file_accession"]))
        peak = CHIP / "selected_files" / f'{assay["file_accession"]}.bed.gz'
        assert hashlib.md5(peak.read_bytes()).hexdigest() == assay["md5sum"]
        shutil.copyfile(peak, stage / "peaks" / peak.name)
        selection.append({"tf": tf, "motif": motif, "gene": gene, "motif_label": label,
                          "eligible_profiles": len(eligible), **assay})
    assert len(selection) >= 25
    with (stage / "panel.tsv").open("w") as out:
        writer = csv.DictWriter(out, fieldnames=list(selection[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(selection)
    chosen = {r["motif"] for r in selection}
    assert len(chosen) == len(selection)
    (stage / "motifs.meme").write_text(blocks[0] + "".join(b for b in blocks[1:] if b.split()[1] in chosen))
    print("Frozen assay/profile pairs:", len(selection))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
