#!/usr/bin/env python3
"""Combine 97 baselineLD v2.2 columns + 3 disjoint partitions (FOODIE_only, Shared_F_D, DNaseFP_only)."""

from __future__ import annotations

import argparse
import gzip
import json
import os
from pathlib import Path

BASE_DIR = Path(
    "/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc/split_annot/FOODIE260818EXT1020.K562.FOODIE.FP10.hg38"
)
BASE_STEM = "FOODIE260818EXT1020.K562.FOODIE.FP10.hg38"
SUMSTATS_DIR = Path(
    "/__vartfbridge__/ldsc/gwas_munged_29_blood_traits_rmMHC_N408112_20260819"
)
PARTS = ["FOODIE_only", "Shared_F_D", "DNaseFP_only"]
JOINT_STEM = "joint_3part_FOODIE_DNaseFP_FP10"


def atomic_text(dest: Path, text: str) -> None:
    tmp = dest.with_suffix(dest.suffix + f".tmp.{os.getpid()}")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, dest)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    args = parser.parse_args()
    root = args.root.resolve()
    pdirs = [root / "annots" / p for p in PARTS]
    jdir = root / "annots" / JOINT_STEM
    jdir.mkdir(parents=True, exist_ok=True)

    tot_snps = 0
    part_snps = [0, 0, 0]
    part_m550 = [0.0, 0.0, 0.0]
    m550_base = 0.0
    overlaps = 0

    for ch in range(1, 23):
        for suf in ("l2.M", "l2.M_5_50"):
            bv = (BASE_DIR / f"{BASE_STEM}.{ch}.{suf}").read_text().strip().split()
            assert len(bv) == 98, (ch, suf, len(bv))
            pvals = []
            for p, pd in zip(PARTS, pdirs):
                ev = (pd / f"{p}.{ch}.{suf}").read_text().strip().split()
                assert len(ev) == 98, (ch, p, suf, len(ev))
                pvals.append(ev[-1])
            if suf == "l2.M_5_50":
                m550_base += float(bv[0])
                for i in range(3):
                    part_m550[i] += float(pvals[i])
            atomic_text(jdir / f"{JOINT_STEM}.{ch}.{suf}", "\t".join(bv[:97] + pvals) + "\n")

        a_out = jdir / f"{JOINT_STEM}.{ch}.annot"
        a_tmp = a_out.with_suffix(f".annot.tmp.{os.getpid()}")
        with (BASE_DIR / f"{BASE_STEM}.{ch}.annot").open() as fb, \
             (pdirs[0] / f"{PARTS[0]}.{ch}.annot").open() as f0, \
             (pdirs[1] / f"{PARTS[1]}.{ch}.annot").open() as f1, \
             (pdirs[2] / f"{PARTS[2]}.{ch}.annot").open() as f2, \
             a_tmp.open("w") as fo:
            bh = fb.readline().rstrip("\n").split("\t")
            hs = [fh.readline().rstrip("\n").split("\t") for fh in (f0, f1, f2)]
            assert len(bh) == 102
            for h in hs:
                assert len(h) == 102 and h[:101] == bh[:101]
            fo.write("\t".join(bh[:101] + PARTS) + "\n")
            for bl in fb:
                ls = [fh.readline() for fh in (f0, f1, f2)]
                bp = bl.rstrip("\n").split("\t")
                ps = [l.rstrip("\n").split("\t") for l in ls]
                for p in ps:
                    assert p[:4] == bp[:4]
                vs = [p[-1] for p in ps]
                fo.write("\t".join(bp[:101] + vs) + "\n")
                s = 0
                for i, v in enumerate(vs):
                    if v == "1":
                        part_snps[i] += 1
                        s += 1
                if s > 1:
                    overlaps += 1
                tot_snps += 1
            for fh in (f0, f1, f2):
                assert not fh.readline()
        os.replace(a_tmp, a_out)

        l_out = jdir / f"{JOINT_STEM}.{ch}.l2.ldscore.gz"
        l_tmp = l_out.with_suffix(f".gz.tmp.{os.getpid()}")
        with gzip.open(BASE_DIR / f"{BASE_STEM}.{ch}.l2.ldscore.gz", "rt") as gb, \
             gzip.open(pdirs[0] / f"{PARTS[0]}.{ch}.l2.ldscore.gz", "rt") as g0, \
             gzip.open(pdirs[1] / f"{PARTS[1]}.{ch}.l2.ldscore.gz", "rt") as g1, \
             gzip.open(pdirs[2] / f"{PARTS[2]}.{ch}.l2.ldscore.gz", "rt") as g2, \
             gzip.open(l_tmp, "wt", compresslevel=3) as go:
            bh = gb.readline().rstrip("\n").split("\t")
            hs = [gh.readline().rstrip("\n").split("\t") for gh in (g0, g1, g2)]
            assert len(bh) == 101
            for h in hs:
                assert len(h) == 101 and h[:100] == bh[:100]
            go.write("\t".join(bh[:100] + [f"{p}L2" for p in PARTS]) + "\n")
            for bl in gb:
                ls = [gh.readline() for gh in (g0, g1, g2)]
                bp = bl.rstrip("\n").split("\t")
                ps = [l.rstrip("\n").split("\t") for l in ls]
                for p in ps:
                    assert p[:3] == bp[:3]
                go.write("\t".join(bp[:100] + [p[-1] for p in ps]) + "\n")
            for gh in (g0, g1, g2):
                assert not gh.readline()
        os.replace(l_tmp, l_out)
        print(f"MERGED chr{ch} done", flush=True)

    sumstats = sorted(SUMSTATS_DIR.glob("*_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz"))
    assert len(sumstats) == 29
    rdir = root / "results" / JOINT_STEM
    rdir.mkdir(parents=True, exist_ok=True)
    tasks = ["task_id\tmodel\ttrait\tsumstats\tannot_dir\tresults_dir\texpected_result"]
    for tid, ss in enumerate(sumstats):
        trait = ss.name.replace("_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz", "")
        exp = rdir / f"{trait}_baseline_plus_{JOINT_STEM}_ldsc.results"
        tasks.append(f"{tid}\t{JOINT_STEM}\t{trait}\t{ss}\t{jdir}\t{rdir}\t{exp}")

    atomic_text(root / "tasks.tsv", "\n".join(tasks) + "\n")
    meta = {
        "total_snps": tot_snps,
        "M_5_50_base": m550_base,
        "part_snps": dict(zip(PARTS, part_snps)),
        "part_M_5_50": dict(zip(PARTS, part_m550)),
        "overlap_snps_between_disjoint_parts": overlaps,
        "n_tasks": len(sumstats),
    }
    atomic_text(root / "prep_3part.ok", json.dumps(meta, indent=2) + "\n")
    print("PREP_3PART_OK", json.dumps(meta), flush=True)


if __name__ == "__main__":
    main()
