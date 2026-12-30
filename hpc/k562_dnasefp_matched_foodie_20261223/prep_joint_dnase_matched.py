#!/usr/bin/env python3
"""Merge FOODIE_FP10 (97 baseline + FOODIE) with DNaseFP_matched_FOODIE_FP10 (1 col) and build 58 tasks."""

from __future__ import annotations

import argparse
import gzip
import json
import os
from pathlib import Path

FOODIE_DIR = Path(
    "/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc/split_annot/FOODIE260818EXT1020.K562.FOODIE.FP10.hg38"
)
FOODIE_STEM = "FOODIE260818EXT1020.K562.FOODIE.FP10.hg38"
SUMSTATS_DIR = Path(
    "/__vartfbridge__/ldsc/gwas_munged_29_blood_traits_rmMHC_N408112_20260819"
)


def atomic_text(dest: Path, text: str) -> None:
    tmp = dest.with_suffix(dest.suffix + f".tmp.{os.getpid()}")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, dest)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--matched-stem", default="DNaseFP_matched_FOODIE_FP10")
    parser.add_argument("--joint-stem", default="joint_FOODIE_vs_DNaseFP_matched_FP10")
    args = parser.parse_args()
    root = args.root.resolve()
    m_dir = root / "annots" / args.matched_stem
    j_dir = root / "annots" / args.joint_stem
    j_dir.mkdir(parents=True, exist_ok=True)

    tot_snps = tot_f = tot_m = tot_both = 0
    for ch in range(1, 23):
        for suf in ("l2.M", "l2.M_5_50"):
            bv = (FOODIE_DIR / f"{FOODIE_STEM}.{ch}.{suf}").read_text().strip().split()
            ev = (m_dir / f"{args.matched_stem}.{ch}.{suf}").read_text().strip().split()
            assert len(bv) == 98 and len(ev) == 98, (ch, suf, len(bv), len(ev))
            atomic_text(j_dir / f"{args.joint_stem}.{ch}.{suf}", "\t".join(bv + [ev[-1]]) + "\n")

        a_out = j_dir / f"{args.joint_stem}.{ch}.annot"
        a_tmp = a_out.with_suffix(f".annot.tmp.{os.getpid()}")
        with (FOODIE_DIR / f"{FOODIE_STEM}.{ch}.annot").open() as fb, \
             (m_dir / f"{args.matched_stem}.{ch}.annot").open() as fe, \
             a_tmp.open("w") as fo:
            bh = fb.readline().rstrip("\n").split("\t")
            eh = fe.readline().rstrip("\n").split("\t")
            assert len(bh) == 102 and len(eh) == 102 and bh[:101] == eh[:101], f"chr{ch} annot header mismatch"
            fo.write("\t".join(bh + [eh[-1]]) + "\n")
            for bl in fb:
                el = fe.readline()
                bp = bl.rstrip("\n").split("\t")
                ep = el.rstrip("\n").split("\t")
                assert bp[:4] == ep[:4], f"chr{ch} annot key mismatch"
                fo.write("\t".join(bp + [ep[-1]]) + "\n")
                bv1 = 1 if bp[-1] == "1" else 0
                ev1 = 1 if ep[-1] == "1" else 0
                tot_f += bv1
                tot_m += ev1
                tot_both += (bv1 & ev1)
                tot_snps += 1
            assert not fe.readline(), f"chr{ch} extra trailing annot row"
        os.replace(a_tmp, a_out)

        l_out = j_dir / f"{args.joint_stem}.{ch}.l2.ldscore.gz"
        l_tmp = l_out.with_suffix(f".gz.tmp.{os.getpid()}")
        with gzip.open(FOODIE_DIR / f"{FOODIE_STEM}.{ch}.l2.ldscore.gz", "rt") as gb, \
             gzip.open(m_dir / f"{args.matched_stem}.{ch}.l2.ldscore.gz", "rt") as ge, \
             gzip.open(l_tmp, "wt", compresslevel=3) as go:
            bh = gb.readline().rstrip("\n").split("\t")
            eh = ge.readline().rstrip("\n").split("\t")
            assert len(bh) == 101 and len(eh) == 101 and bh[:100] == eh[:100], f"chr{ch} l2 header mismatch"
            go.write("\t".join(bh + [eh[-1]]) + "\n")
            for bl in gb:
                el = ge.readline()
                bp = bl.rstrip("\n").split("\t")
                ep = el.rstrip("\n").split("\t")
                assert bp[:3] == ep[:3], f"chr{ch} l2 key mismatch"
                go.write("\t".join(bp + [ep[-1]]) + "\n")
            assert not ge.readline(), f"chr{ch} extra trailing l2 row"
        os.replace(l_tmp, l_out)
        print(f"MERGED chr{ch} done", flush=True)

    sumstats = sorted(SUMSTATS_DIR.glob("*_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz"))
    assert len(sumstats) == 29
    tasks = ["task_id\tmodel\ttrait\tsumstats\tannot_dir\tresults_dir\texpected_result"]
    tid = 0
    for model, adir in [(args.matched_stem, m_dir), (args.joint_stem, j_dir)]:
        rdir = root / "results" / model
        rdir.mkdir(parents=True, exist_ok=True)
        for ss in sumstats:
            trait = ss.name.replace("_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz", "")
            exp = rdir / f"{trait}_baseline_plus_{model}_ldsc.results"
            tasks.append(f"{tid}\t{model}\t{trait}\t{ss}\t{adir}\t{rdir}\t{exp}")
            tid += 1

    atomic_text(root / "tasks.tsv", "\n".join(tasks) + "\n")
    meta = {
        "total_snps": tot_snps,
        "foodie_fp10_snps": tot_f,
        "dnase_matched_fp10_snps": tot_m,
        "overlap_snps": tot_both,
        "overlap_pct_of_foodie": round(tot_both / tot_f * 100.0, 2) if tot_f else 0.0,
        "n_tasks": tid,
    }
    atomic_text(root / "prep_joint.ok", json.dumps(meta, indent=2) + "\n")
    print("PREP_JOINT_OK", json.dumps(meta), flush=True)


if __name__ == "__main__":
    main()
