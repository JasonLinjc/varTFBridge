#!/usr/bin/env python3
"""Read-only, genome-wide comparison of archived and EUR_CELL_2020 GCTB.

Remote access streams compact *whole-genome* results to local gzip files;
no local candidate IDs or datasets are sent to the HPC. Source results are
never changed. PIP thresholds are inclusive; absent SNPs are not zero PIPs.
Index is only a lookup accelerator: every matched SNP name is checked exactly.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path
import shlex
import subprocess
import time

import numpy as np
import pandas as pd


TRAITS = {
    "MCH": "mean_corpuscular_hemoglobin",
    "MCV": "mean_corpuscular_volume",
    "RBCDW": "red_cell_distribution_width",
    "RBC": "red_blood_cell_count",
    "MSCV": "mean_sphered_cell_volume",
    "MCHC": "mean_corpuscular_hemoglobin_concentration",
    "RC": "reticulocyte_count",
    "RP": "reticulocyte_percentage",
    "HLDRC": "high_light_scatter_reticulocyte_count",
    "HLSRP": "high_light_scatter_reticulocyte_percentage",
    "IRF": "immature_reticulocyte_fraction",
    "Lymphocyte": "lymphocyte_count",
    "LP": "lymphocyte_percentage",
    "HC": "hemoglobin",
    "HP": "hematocrit",
}
REMOTE = "/__vartfbridge__/work/blood15_gctb_eurcell_hg38_20260907"
COLS = ["Index", "Name", "A1", "A2", "PIP", "A1Effect", "GelmanRubin_R", "Position"]
DTYPES = {"Index": "int32", "Name": str, "A1": "category", "A2": "category",
          "PIP": "float64", "A1Effect": "float64", "GelmanRubin_R": "float64",
          "Position": "int32"}
THRESHOLDS = [0.1, 0.5, 0.9, 0.95]


def ssh_command(command):
    return ["ssh", "-o", "BatchMode=yes", "-o", "ControlMaster=no",
            "-o", "ControlPath=none", "cluster.invalid", command]


def fetch_one(trait, out):
    target = out / "new_compact" / f"{trait}.tsv.gz"
    if target.exists() and target.with_suffix(".complete").exists():
        return target
    target.parent.mkdir(parents=True, exist_ok=True)
    # Header-name based extraction also handles GCTB's varying Pi columns.
    awk = ('BEGIN {OFS="\t"} NR==1 {for(i=1;i<=NF;i++) h[$i]=i; '
           'print "Index","Name","A1","A2","PIP","A1Effect","GelmanRubin_R","Position"; next} '
           '{print $h["Index"],$h["Name"],$h["A1"],$h["A2"],$h["PIP"],'
           '$h["A1Effect"],$h["GelmanRubin_R"],$h["Position"]}')
    command = "set -o pipefail; awk " + shlex.quote(awk) + " " + shlex.quote(
        f"{REMOTE}/results/{trait}.snpRes") + " | gzip -1"
    start = time.monotonic()
    with target.with_suffix(".partial").open("wb") as handle:
        subprocess.run(ssh_command(command), stdout=handle, check=True)
    target.with_suffix(".partial").rename(target)
    target.with_suffix(".complete").write_text("whole-genome extraction complete\n")
    print(f"FETCHED {trait}: {target.stat().st_size / 1e6:.1f} MB, "
          f"{time.monotonic() - start:.0f}s", flush=True)
    return target


def summarize(frame, prefix):
    p = frame.PIP.to_numpy()
    r = frame.GelmanRubin_R.to_numpy()
    result = {f"{prefix}_rows": len(frame),
              f"{prefix}_pip_invalid": int((~np.isfinite(p) | (p < 0) | (p > 1)).sum()),
              f"{prefix}_rhat_gt_1_2": int((r > 1.2).sum()),
              f"{prefix}_rhat_nonfinite": int((~np.isfinite(r)).sum()),
              f"{prefix}_position_nonpositive": int((frame.Position <= 0).sum())}
    for cutoff in THRESHOLDS:
        result[f"{prefix}_pip_ge_{cutoff}"] = int((p >= cutoff).sum())
        result[f"{prefix}_pip_ge_{cutoff}_rhat_gt_1_2"] = int(((p >= cutoff) & (r > 1.2)).sum())
    return result


def safe_corr(x, y):
    paired = pd.DataFrame({"x": x, "y": y}).dropna()
    if len(paired) < 2 or paired.x.nunique() < 2 or paired.y.nunique() < 2:
        return float("nan")
    return paired.x.corr(paired.y)


def compare_one(old_label, trait, args, candidate_ids):
    out = args.out
    output = out / f"{old_label}__{trait}.json"
    if output.exists():
        return json.loads(output.read_text())
    print(f"COMPARING {old_label} -> {trait}", flush=True)
    new_path = out / "new_compact" / f"{trait}.tsv.gz"
    deadline = time.monotonic() + 1800
    while not new_path.with_suffix(".complete").exists():
        if not args.wait_for_download or time.monotonic() > deadline:
            raise FileNotFoundError(f"No complete download: {new_path}")
        time.sleep(5)
    new = pd.read_csv(new_path, sep="\t", dtype=DTYPES)
    assert new.Index.is_unique, "Duplicated new Index"
    assert new.Name.is_unique, "Duplicated new SNP ID"
    new.set_index("Index", inplace=True, verify_integrity=True)
    stats = {"old_label": old_label, "new_trait": trait,
             "mapping_status": "provisional" if old_label in {"HC", "HP", "LP"} else "matched_label",
             "old_source": str(args.old / f"{old_label}.snpRes"),
             "new_source": f"{REMOTE}/results/{trait}.snpRes"}
    stats.update(summarize(new, "new"))
    metadata_path = out / "new_run_metadata.json"
    skeptical = set()
    if metadata_path.exists():
        metadata = json.loads(metadata_path.read_text())
        skeptical = {line.split()[1] for line in metadata[f"results/{trait}.skepticalSNPs"].splitlines()}
    stats["new_skeptical_n"] = len(skeptical)
    new_pass = (new.GelmanRubin_R <= 1.2) & np.isfinite(new.GelmanRubin_R) & ~new.Name.isin(skeptical)
    for c in THRESHOLDS:
        stats[f"new_ge_{c}_rhat_le_1_2_not_skeptical"] = int(((new.PIP >= c) & new_pass).sum())
    seen = np.zeros(int(new.index.max()) + 1, dtype=bool)
    old_indices = np.zeros_like(seen)
    details, candidates = [], []
    sums = np.zeros(6, dtype=np.float64)  # n, x, y, xx, yy, xy
    reader = pd.read_csv(args.old / f"{old_label}.snpRes", sep="\t", usecols=COLS,
                         dtype=DTYPES, chunksize=250_000)
    for old in reader:
        idx = old.Index.to_numpy()
        assert old.Index.is_unique and not old_indices[idx].any(), "Duplicated old Index"
        old_indices[idx] = True
        for key, value in summarize(old, "old").items():
            stats[key] = stats.get(key, 0) + value
        matched = new.reindex(idx).reset_index(drop=True)
        old.reset_index(drop=True, inplace=True)
        present = matched.Name.notna().to_numpy()
        # Never silently join by position or Index alone.
        mismatch = present & (old.Name.to_numpy() != matched.Name.to_numpy())
        if mismatch.any():
            reader.close()
            raise ValueError(f"Index/name mismatch: {old.loc[mismatch, COLS].head()}")
        seen[idx[present]] = True
        x, y = old.PIP.to_numpy(), matched.PIP.to_numpy()
        valid = present & np.isfinite(x) & np.isfinite(y) & (x >= 0) & (x <= 1) & (y >= 0) & (y <= 1)
        same = ((old.A1.astype(str).to_numpy() == matched.A1.astype(str).to_numpy()) &
                (old.A2.astype(str).to_numpy() == matched.A2.astype(str).to_numpy()))
        swap = ((old.A1.astype(str).to_numpy() == matched.A2.astype(str).to_numpy()) &
                (old.A2.astype(str).to_numpy() == matched.A1.astype(str).to_numpy()))
        stats["shared_snps"] = stats.get("shared_snps", 0) + int(present.sum())
        for key, mask in {"same_alleles": same, "swapped_alleles": swap,
                          "allele_mismatch": ~(same | swap)}.items():
            stats[key] = stats.get(key, 0) + int((present & mask).sum())
        stats["valid_shared_pips"] = stats.get("valid_shared_pips", 0) + int(valid.sum())
        xv, yv = x[valid], y[valid]
        sums += [len(xv), xv.sum(), yv.sum(), np.dot(xv, xv), np.dot(yv, yv), np.dot(xv, yv)]
        for c in THRESHOLDS:
            for key, mask in {
                f"shared_old_ge_{c}": valid & (x >= c),
                f"shared_new_ge_{c}": valid & (y >= c),
                f"both_ge_{c}": valid & (x >= c) & (y >= c),
                f"old_ge_{c}_absent_new": (x >= c) & ~present,
            }.items():
                stats[key] = stats.get(key, 0) + int(mask.sum())
        selected = ((x >= 0.1) | (y >= 0.1))
        is_candidate = old.Name.isin(candidate_ids).to_numpy()
        keep = selected | is_candidate
        tab = pd.DataFrame({"old_label": old_label, "new_trait": trait,
                            "snp": old.Name[keep].to_numpy(),
                            "old_a1": old.A1[keep].astype(str).to_numpy(),
                            "old_a2": old.A2[keep].astype(str).to_numpy(),
                            "new_a1": matched.A1[keep].astype(str).to_numpy(),
                            "new_a2": matched.A2[keep].astype(str).to_numpy(),
                            "old_pip": x[keep], "new_pip": y[keep],
                            "old_posterior_effect": old.A1Effect[keep].to_numpy(),
                            "new_posterior_effect": matched.A1Effect[keep].to_numpy(),
                            "old_rhat": old.GelmanRubin_R[keep].to_numpy(),
                            "new_rhat": matched.GelmanRubin_R[keep].to_numpy(),
                            "allele_alignment": np.where(~present[keep], "absent_new",
                                np.where(same[keep], "same", np.where(swap[keep], "swapped", "mismatch")))})
        details.append(tab.loc[selected[keep]])
        candidates.append(tab.loc[is_candidate[keep]])
    reader.close()
    unmatched_new = new.loc[~seen[new.index.to_numpy()]]
    stats["old_only_snps"] = stats["old_rows"] - stats["shared_snps"]
    stats["new_only_snps"] = len(unmatched_new)
    for c in THRESHOLDS:
        stats[f"new_ge_{c}_absent_old"] = int((unmatched_new.PIP >= c).sum())
    missing_old = unmatched_new.loc[(unmatched_new.PIP >= 0.1) | unmatched_new.Name.isin(candidate_ids)]
    if len(missing_old):
        tab = pd.DataFrame({"old_label": old_label, "new_trait": trait,
                            "snp": missing_old.Name.to_numpy(), "new_a1": missing_old.A1.astype(str).to_numpy(),
                            "new_a2": missing_old.A2.astype(str).to_numpy(),
                            "new_pip": missing_old.PIP.to_numpy(),
                            "new_posterior_effect": missing_old.A1Effect.to_numpy(),
                            "new_rhat": missing_old.GelmanRubin_R.to_numpy(), "allele_alignment": "absent_old"})
        details.append(tab.loc[tab.new_pip >= 0.1])
        candidates.append(tab.loc[tab.snp.isin(candidate_ids)])
    detail = pd.concat(details, ignore_index=True)
    cand = pd.concat(candidates, ignore_index=True)
    for frame in [detail, cand]:
        frame["delta_pip"] = frame.new_pip - frame.old_pip
        frame["new_skeptical"] = frame.snp.isin(skeptical)
        frame["new_effect_aligned_to_old_a1"] = frame.new_posterior_effect * frame.allele_alignment.map(
            {"same": 1, "swapped": -1})
    common_detail = detail.dropna(subset=["old_pip", "new_pip"])
    stats["pip_pearson_union_ge_0_1"] = safe_corr(common_detail.old_pip, common_detail.new_pip)
    # Pearson correlation of average ranks is Spearman; avoids a SciPy dependency.
    stats["pip_spearman_union_ge_0_1"] = safe_corr(common_detail.old_pip.rank(), common_detail.new_pip.rank())
    stats["union_ge_0_1_shared_n"] = len(common_detail)
    n, sx, sy, sxx, syy, sxy = sums
    stats["pip_pearson_all_shared"] = float((n*sxy-sx*sy) / np.sqrt((n*sxx-sx*sx)*(n*syy-sy*sy)))
    aligned = common_detail.loc[common_detail.allele_alignment.isin(["same", "swapped"])]
    stats["posterior_effect_pearson_union_ge_0_1"] = safe_corr(aligned.old_posterior_effect, aligned.new_effect_aligned_to_old_a1)
    high = aligned.loc[(aligned.old_pip >= 0.9) & (aligned.new_pip >= 0.9)]
    stats["both_ge_0_9_sign_n"] = len(high)
    stats["both_ge_0_9_sign_agree"] = int((np.sign(high.old_posterior_effect) == np.sign(high.new_effect_aligned_to_old_a1)).sum())
    detail.to_csv(out / f"{old_label}__{trait}.high_pip_union.tsv", sep="\t", index=False)
    cand.to_csv(out / f"{old_label}__{trait}.candidates.tsv", sep="\t", index=False)
    output.write_text(json.dumps(stats, indent=2) + "\n")
    print(f"DONE {old_label}: old/new/shared PIP>=0.9 "
          f"{stats['old_pip_ge_0.9']}/{stats['new_pip_ge_0.9']}/{stats['both_ge_0.9']}; "
          f"r={stats['pip_pearson_all_shared']:.3f}", flush=True)
    return stats


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["fetch", "metadata", "compare"])
    p.add_argument("--out", type=Path, default=Path("results/blood15_gctb_old_new_20260908"))
    p.add_argument("--old", type=Path, default=Path("data/GWFM_erythroids/snpRes_hg38"))
    p.add_argument("--labels", nargs="*", default=list(TRAITS))
    p.add_argument("--fetch-workers", type=int, default=2)
    p.add_argument("--wait-for-download", action="store_true")
    p.add_argument("--panel", type=Path, default=Path("results/K562_new_FOODIE_finemap/integrated_experimental_prioritization/K562_variant_gene_trait_mechanistic_hypotheses.tsv"))
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.mode == "metadata":
        code = ("import pathlib,json; root=pathlib.Path(" + repr(REMOTE) + "); "
                "pats=['results/*.lcsRes','results/*.parRes','results/*.skepticalSNPs',"
                "'qc/*.json','run_metadata/*.tsv']; "
                "print(json.dumps({str(p.relative_to(root)):p.read_text() "
                "for pat in pats for p in root.glob(pat)}))")
        content = subprocess.check_output(ssh_command("python3 -c " + shlex.quote(code)))
        json.loads(content)  # Validate before saving the snapshot.
        (args.out / "new_run_metadata.json").write_bytes(content)
        print(f"Saved {len(content)} bytes of run metadata")
    elif args.mode == "fetch":
        with ThreadPoolExecutor(max_workers=args.fetch_workers) as pool:
            list(pool.map(lambda label: fetch_one(TRAITS[label], args.out), args.labels))
    else:
        panel = pd.read_csv(args.panel, sep="\t", dtype=str)
        candidate_ids = set(panel.astype(str).stack().loc[lambda s: s.str.fullmatch(r"rs\d+")])
        stats = [compare_one(label, TRAITS[label], args, candidate_ids) for label in args.labels]
        # Include already finished traits when resuming a subset.
        all_stats = [json.loads(f.read_text()) for f in sorted(args.out.glob("*__*.json"))]
        pd.DataFrame(all_stats).to_csv(args.out / "trait_comparison.tsv", sep="\t", index=False)
        tables = [pd.read_csv(f, sep="\t") for f in sorted(args.out.glob("*__*.candidates.tsv"))]
        pd.concat(tables, ignore_index=True).to_csv(args.out / "candidate_comparison.tsv", sep="\t", index=False)
        print(f"SUMMARY: {len(all_stats)} trait comparisons", flush=True)


if __name__ == "__main__":
    main()
