#!/usr/bin/env python3
"""Build 4 combined single-prefix K562 S-LDSC annotation sets (zero LD recompute).

Verifies exact SNP-key alignment and baselineLD-97 header identity across all
22 autosomes before writing combined .annot, .l2.ldscore.gz, .l2.M, and
.l2.M_5_50 files into a new versioned directory.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import os
from pathlib import Path

RUNS_SPLIT = Path(
    "/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc/split_annot"
)
SUMSTATS_DIR = Path(
    "/__vartfbridge__/ldsc/gwas_munged_29_blood_traits_rmMHC_N408112_20260819"
)

SRC = {
    "foodie_fp10": "FOODIE260818EXT1020.K562.FOODIE.FP10.hg38",
    "dnase_fp10": "K562METHOD29EXT10.K562.DNaseFP10.hg38",
    "cfoot_fp10": "FOOTTRACK20260907.K562.FootTrack.FP10.hg38",
    "foodie_fpraw": "FOODIE260818.K562.FOODIE.FPraw.hg38",
    "dnase_fpraw": "DNASEFP29.K562.DNaseFP.ENCFF771QAQ.hg38",
    "cfoot_fpraw": "FOOTTRACK20260907.K562.FootTrack.FPraw.hg38",
}

MODELS = [
    ("joint_FP10_3way", "foodie_fp10", ["dnase_fp10", "cfoot_fp10"]),
    ("joint_FPraw_3way", "foodie_fpraw", ["dnase_fpraw", "cfoot_fpraw"]),
    ("pair_FP10_FOODIE_DNaseFP", "foodie_fp10", ["dnase_fp10"]),
    ("pair_FP10_FOODIE_cFOOT", "foodie_fp10", ["cfoot_fp10"]),
]


def _src_path(key: str, chrom: int, suffix: str) -> Path:
    stem = SRC[key]
    return RUNS_SPLIT / stem / f"{stem}.{chrom}.{suffix}"


def _atomic_write_text(dest: Path, content: str) -> None:
    tmp = dest.with_suffix(dest.suffix + f".tmp.{os.getpid()}")
    tmp.write_text(content, encoding="utf-8")
    os.replace(tmp, dest)


def _merge_chrom(out_dir: Path, model_name: str, base_key: str, extra_keys: list[str], chrom: int) -> dict:
    # 1. Verify and merge .l2.M and .l2.M_5_50
    m_info = {}
    for suf in ("l2.M", "l2.M_5_50"):
        base_vals = _src_path(base_key, chrom, suf).read_text(encoding="utf-8").strip().split()
        if len(base_vals) != 98:
            raise ValueError(f"{base_key} chr{chrom} {suf}: expected 98 cols, got {len(base_vals)}")
        merged = list(base_vals)
        for ek in extra_keys:
            ev = _src_path(ek, chrom, suf).read_text(encoding="utf-8").strip().split()
            if len(ev) != 98:
                raise ValueError(f"{ek} chr{chrom} {suf}: expected 98 cols, got {len(ev)}")
            merged.append(ev[-1])
        _atomic_write_text(out_dir / f"{model_name}.{chrom}.{suf}", "\t".join(merged) + "\n")
        m_info[suf] = [float(x) for x in merged[97:]]

    # 2. Verify and merge .annot (plain TSV)
    annot_out = out_dir / f"{model_name}.{chrom}.annot"
    annot_tmp = annot_out.with_suffix(f".annot.tmp.{os.getpid()}")
    f_base = _src_path(base_key, chrom, "annot").open("r", encoding="utf-8")
    f_extras = [_src_path(ek, chrom, "annot").open("r", encoding="utf-8") for ek in extra_keys]
    n_annot_rows = 0
    overlap_stats = {f"sum_col{i}": 0 for i in range(1 + len(extra_keys))}
    overlap_stats["foodie_and_first_extra"] = 0
    overlap_stats["foodie_and_all_extras"] = 0
    try:
        with annot_tmp.open("w", encoding="utf-8") as fout:
            bh = f_base.readline().rstrip("\n").split("\t")
            if len(bh) != 102:
                raise ValueError(f"{base_key} chr{chrom} annot header len {len(bh)} != 102")
            extra_names = []
            for ek, fe in zip(extra_keys, f_extras):
                eh = fe.readline().rstrip("\n").split("\t")
                if len(eh) != 102 or eh[:101] != bh[:101]:
                    raise ValueError(f"{ek} chr{chrom} annot header mismatch vs {base_key}")
                extra_names.append(eh[-1])
            fout.write("\t".join(bh + extra_names) + "\n")
            for bline in f_base:
                bp = bline.rstrip("\n").split("\t")
                extra_vals = []
                for ek, fe in zip(extra_keys, f_extras):
                    eline = fe.readline()
                    if not eline:
                        raise ValueError(f"{ek} chr{chrom} annot truncated at row {n_annot_rows}")
                    ep = eline.rstrip("\n").split("\t")
                    if ep[:4] != bp[:4]:
                        raise ValueError(f"{ek} chr{chrom} annot key mismatch row {n_annot_rows}: {ep[:4]} vs {bp[:4]}")
                    extra_vals.append(ep[-1])
                fout.write("\t".join(bp + extra_vals) + "\n")
                b_val = 1 if bp[-1] == "1" else 0
                e_vals = [1 if v == "1" else 0 for v in extra_vals]
                overlap_stats["sum_col0"] += b_val
                for i, ev in enumerate(e_vals):
                    overlap_stats[f"sum_col{i+1}"] += ev
                if b_val and e_vals[0]:
                    overlap_stats["foodie_and_first_extra"] += 1
                if b_val and all(e_vals):
                    overlap_stats["foodie_and_all_extras"] += 1
                n_annot_rows += 1
            for ek, fe in zip(extra_keys, f_extras):
                if fe.readline():
                    raise ValueError(f"{ek} chr{chrom} annot has extra trailing rows")
    finally:
        f_base.close()
        for fe in f_extras:
            fe.close()
    os.replace(annot_tmp, annot_out)

    # 3. Verify and merge .l2.ldscore.gz
    l2_out = out_dir / f"{model_name}.{chrom}.l2.ldscore.gz"
    l2_tmp = l2_out.with_suffix(f".gz.tmp.{os.getpid()}")
    g_base = gzip.open(_src_path(base_key, chrom, "l2.ldscore.gz"), "rt", encoding="utf-8")
    g_extras = [gzip.open(_src_path(ek, chrom, "l2.ldscore.gz"), "rt", encoding="utf-8") for ek in extra_keys]
    n_l2_rows = 0
    try:
        with gzip.open(l2_tmp, "wt", encoding="utf-8", compresslevel=3) as gout:
            bh = g_base.readline().rstrip("\n").split("\t")
            if len(bh) != 101:
                raise ValueError(f"{base_key} chr{chrom} l2 header len {len(bh)} != 101")
            extra_l2_names = []
            for ek, ge in zip(extra_keys, g_extras):
                eh = ge.readline().rstrip("\n").split("\t")
                if len(eh) != 101 or eh[:100] != bh[:100]:
                    raise ValueError(f"{ek} chr{chrom} l2 header mismatch vs {base_key}")
                extra_l2_names.append(eh[-1])
            gout.write("\t".join(bh + extra_l2_names) + "\n")
            for bline in g_base:
                bp = bline.rstrip("\n").split("\t")
                extra_vals = []
                for ek, ge in zip(extra_keys, g_extras):
                    eline = ge.readline()
                    if not eline:
                        raise ValueError(f"{ek} chr{chrom} l2 truncated at row {n_l2_rows}")
                    ep = eline.rstrip("\n").split("\t")
                    if ep[:3] != bp[:3]:
                        raise ValueError(f"{ek} chr{chrom} l2 key mismatch row {n_l2_rows}: {ep[:3]} vs {bp[:3]}")
                    extra_vals.append(ep[-1])
                gout.write("\t".join(bp + extra_vals) + "\n")
                n_l2_rows += 1
            for ek, ge in zip(extra_keys, g_extras):
                if ge.readline():
                    raise ValueError(f"{ek} chr{chrom} l2 has extra trailing rows")
    finally:
        g_base.close()
        for ge in g_extras:
            ge.close()
    os.replace(l2_tmp, l2_out)

    if n_annot_rows != n_l2_rows:
        raise ValueError(f"{model_name} chr{chrom}: annot rows {n_annot_rows} != l2 rows {n_l2_rows}")
    return {
        "chrom": chrom,
        "n_snps": n_annot_rows,
        "m_target": m_info["l2.M"],
        "m5_50_target": m_info["l2.M_5_50"],
        "overlap": overlap_stats,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    args = parser.parse_args()
    root = args.root.resolve()
    root.mkdir(parents=True, exist_ok=True)

    sumstats = sorted(SUMSTATS_DIR.glob("*_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz"))
    if len(sumstats) != 29:
        raise RuntimeError(f"Expected 29 sumstats files, found {len(sumstats)}")

    manifest: dict = {"sources": SRC, "models": {}, "n_traits": len(sumstats)}
    tasks: list[str] = ["task_id\tmodel\ttrait\tsumstats\tannot_dir\tresults_dir\texpected_result"]
    task_id = 0

    for model_name, base_key, extra_keys in MODELS:
        out_dir = root / "annots" / model_name
        out_dir.mkdir(parents=True, exist_ok=True)
        res_dir = root / "results" / model_name
        res_dir.mkdir(parents=True, exist_ok=True)
        chrom_stats = []
        tot_snps = 0
        tot_ov = {f"sum_col{i}": 0 for i in range(1 + len(extra_keys))}
        tot_ov["foodie_and_first_extra"] = 0
        tot_ov["foodie_and_all_extras"] = 0
        for chrom in range(1, 23):
            st = _merge_chrom(out_dir, model_name, base_key, extra_keys, chrom)
            chrom_stats.append(st)
            tot_snps += st["n_snps"]
            for k, v in st["overlap"].items():
                tot_ov[k] += v
        manifest["models"][model_name] = {
            "base": SRC[base_key],
            "extras": [SRC[k] for k in extra_keys],
            "n_annot_cols": 98 + len(extra_keys),
            "total_snps": tot_snps,
            "total_overlap": tot_ov,
            "chroms": chrom_stats,
        }
        print(f"BUILT {model_name}: {tot_snps} SNPs, cols={98 + len(extra_keys)}, overlap={tot_ov}", flush=True)

        for ss in sumstats:
            trait = ss.name.replace("_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz", "")
            expected = res_dir / f"{trait}_baseline_plus_{model_name}_ldsc.results"
            tasks.append(f"{task_id}\t{model_name}\t{trait}\t{ss}\t{out_dir}\t{res_dir}\t{expected}")
            task_id += 1

    _atomic_write_text(root / "tasks.tsv", "\n".join(tasks) + "\n")
    _atomic_write_text(root / "manifest.json", json.dumps(manifest, indent=2) + "\n")
    _atomic_write_text(root / "prep.ok", f"ok\ttasks={task_id}\tmodels={len(MODELS)}\ttraits={len(sumstats)}\n")
    print(f"PREP_OK tasks={task_id}", flush=True)


if __name__ == "__main__":
    main()
