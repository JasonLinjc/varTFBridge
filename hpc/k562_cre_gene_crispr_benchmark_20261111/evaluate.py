"""Evaluate frozen K562 CRE–gene predictions against published CRISPR pairs."""
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

ROOT = Path("/__vartfbridge__/work/varTFBridge")
SOURCE = ROOT / "foodie_three_cell_20261020"
THRESHOLD = SOURCE / "resources_v2/input/ENCFF976OKL.bed.gz"
RAW_FP = SOURCE / "input/K562_NDR_Called_Footprints.bed"
SCAFFOLD = ROOT / "foodie_bulk_network_v1_20261021/results/scaffold/K562.reference_network.tsv.gz"
STEM = "EPCrisprBenchmark_combined_data"
SPLITS = {"heldout": "heldout_5_cell_types", "training": "training_K562"}
RULES = ("any_overlap", "prediction_center", "reciprocal50")
GKEY = ["chrom", "start", "end", "gene"]
SCORE_KEY = [*GKEY, "tss"]
PRED_COLUMNS = {
    "#chr": "chrom", "TargetGeneEnsemblID": "gene", "TargetGeneTSS": "tss",
    "Score": "score", "isSelfPromoter": "self_promoter",
}
CALLS = ["rE2G", "rE2G_raw_FP", "rE2G_network", "rE2G_resolved_network"]


def read_table(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def stable(series):
    return series.astype("string").str.split(".", regex=False).str[0]


def checksum(path, method="sha256"):
    digest = hashlib.new(method)
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_experiments(work):
    frames = []
    for cohort, split in SPLITS.items():
        frame = read_table(work / "input" / f"{STEM}.{split}.GRCh38.tsv.gz")
        frame = frame[frame.CellType.eq("K562") & frame.ValidConnection].copy()
        assert frame.Regulated.notna().all()
        frame["cohort"] = cohort
        frame["gene"] = stable(frame.measuredGeneEnsemblId)
        assert frame.gene.str.fullmatch("ENSG[0-9]+").fillna(False).all()
        assert frame.chrom.eq(frame.chrTSS).all() and frame.chromStart.lt(frame.chromEnd).all()
        assert not frame.duplicated(["chrom", "chromStart", "chromEnd", "gene"]).any()
        frames.append(frame)
    tested = pd.concat(frames, ignore_index=True)
    tested.index.name = "test_id"
    assert tested.groupby("cohort").size().to_dict() == {"heldout": 1918, "training": 10356}
    assert tested.groupby("cohort").Regulated.sum().to_dict() == {"heldout": 118, "training": 471}
    by_gene = defaultdict(list)
    for row in tested[tested.cohort.eq("training")].itertuples():
        by_gene[row.chrom, row.gene].append((row.chromStart, row.chromEnd))
    tested["training_overlap"] = [
        r.cohort == "heldout" and any(a < r.chromEnd and b > r.chromStart for a, b in by_gene[r.chrom, r.gene])
        for r in tested.itertuples()
    ]
    return tested


def tile(frame, start, end):
    out = frame.copy()
    out["bin"] = [range(a // 50000, (b - 1) // 50000 + 1) for a, b in zip(out[start], out[end])]
    out = out.explode("bin", ignore_index=True)
    out["bin"] = out.bin.astype(int)
    return out


def candidates(path, tests):
    keys = tests.reset_index()[["test_id", "chrom", "chromStart", "chromEnd", "gene"]]
    binned = tile(keys, "chromStart", "chromEnd")
    genes = set(keys.gene)
    for chunk in read_table(path, usecols=["start", "end", *PRED_COLUMNS], chunksize=300_000):
        chunk = chunk.rename(columns=PRED_COLUMNS)
        chunk = chunk[chunk.gene.isin(genes) & ~chunk.self_promoter].copy()
        if chunk.empty:
            continue
        assert chunk.end.gt(chunk.start).all() and chunk.score.between(0, 1).all()
        pairs = binned.merge(tile(chunk, "start", "end"), on=["chrom", "bin", "gene"])
        pairs["lo"] = pairs[["start", "chromStart"]].max(axis=1)
        pairs["hi"] = pairs[["end", "chromEnd"]].min(axis=1)
        pairs = pairs[pairs.hi.gt(pairs.lo)].drop_duplicates(["test_id", *SCORE_KEY])
        if not pairs.empty:
            yield pairs.drop(columns="bin")


def add_rules(rows):
    rows["any_overlap"] = True
    center = (rows.start + rows.end - 1) // 2
    rows["prediction_center"] = center.ge(rows.chromStart) & center.lt(rows.chromEnd)
    width = rows.hi - rows.lo
    rows["reciprocal50"] = (2 * width).ge(rows.end - rows.start) & (2 * width).ge(rows.chromEnd - rows.chromStart)
    return rows


def intervals(frame, chrom, start, end, keys=()):
    mapping = {}
    for key, group in frame.groupby([chrom, *keys] if keys else chrom, sort=False):
        group = group.sort_values(start)
        mapping[key] = (group[start].to_numpy(), np.maximum.accumulate(group[end].to_numpy()))
    return mapping


def has_overlap(index, key, lo, hi):
    if key not in index:
        return False
    starts, ends = index[key]
    at = np.searchsorted(starts, hi) - 1
    return at >= 0 and ends[at] > lo


def annotate_links(tested, full, work):
    release = add_rules(pd.concat(candidates(THRESHOLD, tested), ignore_index=True))
    assert not release.duplicated(["test_id", *SCORE_KEY]).any()
    if full is not None:
        check = release.merge(full[["test_id", *SCORE_KEY, "score"]], on=["test_id", *SCORE_KEY], suffixes=("_pass", "_all"), how="left", validate="one_to_one")
        assert check.score_all.notna().all()
        np.testing.assert_allclose(check.score_pass, check.score_all, rtol=0, atol=1e-12)
    fp = read_table(RAW_FP, usecols=["Chrom", "Start", "End"])
    raw_index = intervals(fp, "Chrom", "Start", "End")
    edge = read_table(SCAFFOLD, usecols=["chrom", "fp_start", "fp_end", "element_start", "element_end", "target_gene_id", "identity_status"])
    edge = edge.rename(columns={"element_start": "start", "element_end": "end", "target_gene_id": "gene"})
    edge["gene"] = stable(edge.gene)
    edge = edge[edge.gene.isin(tested.gene.unique())].drop_duplicates()
    edge["fp_start"] = edge[["fp_start", "start"]].max(axis=1)
    edge["fp_end"] = edge[["fp_end", "end"]].min(axis=1)
    assert edge.fp_start.lt(edge.fp_end).all()
    network_index = intervals(edge, "chrom", "fp_start", "fp_end", keys=("start", "end", "gene"))
    resolved_index = intervals(edge[edge.identity_status.eq("resolved")], "chrom", "fp_start", "fp_end", keys=("start", "end", "gene"))
    release["rE2G_raw_FP"] = [has_overlap(raw_index, r.chrom, r.lo, r.hi) for r in release.itertuples()]
    for method, index in (("rE2G_network", network_index), ("rE2G_resolved_network", resolved_index)):
        release[method] = [has_overlap(index, (r.chrom, r.start, r.end, r.gene), r.lo, r.hi) for r in release.itertuples()]
    assert (release.rE2G_network <= release.rE2G_raw_FP).all()
    assert (release.rE2G_resolved_network <= release.rE2G_network).all()
    release.to_csv(work / "results/released_prediction_overlaps.tsv.gz", sep="\t", index=False)
    return release


def binary_summary(frame, method):
    call = frame[method]
    truth = frame.Regulated
    tp = int((call & truth).sum())
    n = int(call.sum())
    return {"method": method, "tested": len(frame), "positives": int(truth.sum()),
            "calls": n, "true_positives": tp, "precision": tp / n if n else np.nan,
            "recall": tp / truth.sum() if truth.any() else np.nan}


def delta_bootstrap(frame, method):
    called = frame[frame.rE2G].copy()
    base = called.groupby("gene").Regulated.agg(["sum", "size"])
    if len(base) < 2:
        return np.nan, np.nan
    subset = called[called[method]].groupby("gene").Regulated.agg(["sum", "size"]).reindex(base.index, fill_value=0)
    a, b = base.to_numpy(), subset.to_numpy()
    rng = np.random.default_rng(314159)
    weights = rng.multinomial(len(base), np.full(len(base), 1 / len(base)), size=2000)
    b_counts, a_counts = weights @ b, weights @ a
    good = b_counts[:, 1] > 0
    if not good.any():
        return np.nan, np.nan
    differences = b_counts[good, 0] / b_counts[good, 1] - a_counts[good, 0] / a_counts[good, 1]
    return np.quantile(differences, [0.025, 0.975])


def compare(tested, full, release, work):
    call_stats, coverage, per_screen, shifts = [], [], [], []
    for rule in RULES:
        frame = tested.copy()
        matches = release[release[rule]]
        frame["rE2G"] = frame.index.isin(matches.test_id)
        for method in CALLS[1:]:
            frame[method] = frame.index.isin(matches.loc[matches[method], "test_id"])
        frame["score"] = np.nan
        if full is not None:
            frame["score"] = full[full[rule]].groupby("test_id").score.max()
            assert frame.loc[frame.rE2G, "score"].notna().all()
        frame.to_csv(work / "results" / f"tested_pairs_{rule}.tsv.gz", sep="\t")
        heldout = frame[frame.cohort.eq("heldout")]
        subsets = {
            "heldout": heldout,
            "heldout_no_training_overlap": heldout[~heldout.training_overlap],
            "training": frame[frame.cohort.eq("training")],
        }
        for label, subset in subsets.items():
            ap = subset.dropna(subset=["score", "distanceToTSS"])
            ap_re2g = average_precision_score(ap.Regulated, ap.score) if ap.Regulated.any() else np.nan
            ap_distance = average_precision_score(ap.Regulated, -ap.distanceToTSS.abs()) if ap.Regulated.any() else np.nan
            coverage.append({"rule": rule, "subset": label, "tested": len(subset), "positives": int(subset.Regulated.sum()),
                             "scored": len(ap), "scored_positives": int(ap.Regulated.sum()),
                             "score_AP": ap_re2g, "distance_AP": ap_distance,
                             "scored_prevalence": ap.Regulated.mean()})
            for method in CALLS:
                call_stats.append({"rule": rule, "subset": label, **binary_summary(subset, method)})
                if rule == "any_overlap":
                    for name, screen in subset.groupby("Dataset"):
                        per_screen.append({"subset": label, "screen": name, **binary_summary(screen, method)})
            for method in CALLS[1:]:
                base, plus = binary_summary(subset, "rE2G"), binary_summary(subset, method)
                lo, hi = delta_bootstrap(subset, method)
                shifts.append({"rule": rule, "subset": label, "method": method,
                               "precision_change": plus["precision"] - base["precision"], "gene_boot_ci_low": lo,
                               "gene_boot_ci_high": hi, "recall_change": plus["recall"] - base["recall"]})
    for name, records in (("benchmark_metrics", call_stats), ("score_coverage_ap", coverage), ("per_screen", per_screen), ("foodie_increment", shifts)):
        pd.DataFrame(records).to_csv(work / "summary" / f"{name}.tsv", sep="\t", index=False)


def main(inputs_root, work, threshold_only):
    work.mkdir(parents=True, exist_ok=True)
    (work / "results").mkdir(exist_ok=False)
    (work / "summary").mkdir(exist_ok=False)
    full_path = inputs_root / "input/ENCFF970QAX.bed.gz"
    assert checksum(THRESHOLD, "md5") == "1989f02e1ed38c3831fca8abdfcf3d01"
    tested = read_experiments(inputs_root)
    print("Tested pairs verified:", tested.groupby("cohort").size().to_dict(), flush=True)
    full = None
    if not threshold_only:
        metadata = json.loads((inputs_root / "input/ENCFF970QAX.json").read_text())
        assert metadata["accession"] == "ENCFF970QAX" and metadata["assembly"] == "GRCh38"
        assert checksum(full_path, "md5") == metadata["md5sum"]
        full = add_rules(pd.concat(candidates(full_path, tested), ignore_index=True))
        assert not full.duplicated(["test_id", *SCORE_KEY]).any()
        print("Full prediction overlaps:", len(full), flush=True)
    release = annotate_links(tested, full, work)
    compare(tested, full, release, work)
    paths = [THRESHOLD, RAW_FP, SCAFFOLD, *sorted((inputs_root / "input").glob(f"{STEM}*.gz"))]
    if full is not None:
        paths.append(full_path)
    receipt = {
        "files": {p.name: {"path": str(p), "bytes": p.stat().st_size, "sha256": checksum(p)} for p in paths},
        "full_overlaps": len(full) if full is not None else None, "released_overlaps": len(release),
        "heldout_with_training_region_same_gene_overlap": int(tested.training_overlap.sum()),
        "heldout_positive_with_training_region_same_gene_overlap": int((tested.training_overlap & tested.Regulated).sum()),
    }
    (work / "summary/receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), "--threshold-only" in sys.argv[3:])
