"""Create unique K562 rE2G CRE FASTAs for one common FIMO scan."""
from contextlib import ExitStack
from pathlib import Path
import sys

import pandas as pd
from pyfaidx import Fasta

ROOT = Path("/__vartfbridge__/work/varTFBridge")
LINKS = ROOT / "foodie_three_cell_20261020/resources_v2/input/ENCFF976OKL.bed.gz"
GENOME = Path("/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa")
CRE = ["chrom", "start", "end"]
SHARDS = 16


def main(work):
    output = work / "scan"
    output.mkdir()
    links = pd.read_csv(LINKS, sep="\t").rename(columns={"#chr": "chrom", "TargetGeneEnsemblID": "target"})
    assert links.CellType.eq("K562").all() and links.Score.between(0, 1).all()
    assert links.isSelfPromoter.dtype == bool
    assert not links.duplicated([*CRE, "target", "TargetGeneTSS"]).any()
    links = links.loc[~links.isSelfPromoter].copy()
    assert links.target.str.fullmatch(r"ENSG\d+").all()
    regions = links[CRE].drop_duplicates().sort_values(CRE).reset_index(drop=True)
    regions["cre_id"] = [f"CRE{i:06d}" for i in range(len(regions))]
    links = links.merge(regions, on=CRE, validate="many_to_one")
    regions.to_csv(output / "regions.tsv", sep="\t", index=False)
    links.to_csv(output / "links.tsv.gz", sep="\t", index=False)
    fasta = Fasta(str(GENOME), rebuild=False)
    with ExitStack() as stack:
        handles = [stack.enter_context((output / f"{i:02d}.fa").open("w")) for i in range(SHARDS)]
        for i, region in enumerate(regions.itertuples(index=False)):
            assert 0 <= region.start < region.end <= len(fasta[region.chrom])
            sequence = str(fasta[region.chrom][region.start:region.end]).upper()
            handles[i % SHARDS].write(f">{region.cre_id}\n{sequence}\n")
    fasta.close()
    print(f"{len(regions)} unique CREs across {len(links)} released nonself-promoter links", flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
