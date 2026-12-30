"""Compare Top-1 TF assignments on all frozen K562 CRISPR pairs."""
import gzip
import hashlib
import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta

ROOT = Path("/__vartfbridge__/shared")
PROJECT = Path("/__vartfbridge__/work/varTFBridge")
CRISPR = PROJECT / "k562_cre_gene_crispr_benchmark_20261111/full/results/tested_pairs_any_overlap.tsv.gz"
PREVIOUS = PROJECT / "k562_top1_tf_crispr_20261111"
NETWORK = PROJECT / "foodie_three_cell_20261020"
ANNOTATIONS = PROJECT / "foodie_dnase_comparison_20261026/annotations"
PEAK = ANNOTATIONS / "DNase_DHS.bed"
DNASE = ANNOTATIONS / "DNaseFP_core.bed"
FOODIE = NETWORK / "input/K562_NDR_Called_Footprints.bed"
GENOME = ROOT / "databases/golden_path_hg38/hg38.fa"
DB_META = ROOT / "TFBS_calling_benchmarking/JASPAR2026/ultimate_metadata_table_CORE.tsv"
CONTAINER = ROOT / "TFBS_calling_benchmarking/docker_images/biotools_docker.sif"
METHODS = ("DNase_peak", "DNase_footprint", "FOODIE_footprint")
OUTCOMES = ("chip_at_motif", "chip_at_cre", "chip_summit100")
CRE_KEY = ["chrom", "chromStart", "chromEnd"]


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def tab(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def index_bed(path, extension=0, summit=False):
    regions = defaultdict(list)
    reader = gzip.open if path.suffix == ".gz" else open
    with reader(path, "rt") as f:
        for line in f:
            fields = line.split()
            if not fields or not fields[0].startswith("chr"):
                continue
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            assert 0 <= start < end, path
            if summit:
                shift = int(fields[9])
                if not 0 <= shift < end - start:
                    continue
                center = start + shift
                start, end = max(start, center - 100), min(end, center + 101)
            regions[chrom].append((max(0, start - extension), end + extension))
    index = {}
    for chrom, items in regions.items():
        data = np.asarray(sorted(items), dtype=int)
        index[chrom] = data[:, 0], np.maximum.accumulate(data[:, 1])
    return index


def overlap(index, chrom, start, end):
    if chrom not in index:
        return False
    starts, ends = index[chrom]
    last = np.searchsorted(starts, end, side="left") - 1
    return last >= 0 and ends[last] > start


def cluster_positions(pairs):
    ids = {}
    for chrom, frame in pairs.sort_values(CRE_KEY).groupby("chrom"):
        block, farthest = 0, -1
        for row in frame.itertuples():
            if row.chromStart >= farthest:
                block += 1
            farthest = max(farthest, row.chromEnd)
            ids[row.test_id] = f"{chrom}:{block}"
    return pairs.test_id.map(ids)


def prepare_pairs(work):
    pairs = tab(CRISPR).query("ValidConnection").copy()
    assert len(pairs) == 12274 and pairs.test_id.is_unique and pairs.CellType.eq("K562").all()
    assert not pairs.duplicated(["cohort", *CRE_KEY, "gene"]).any()
    assert (~pairs.training_overlap).all()
    assert pairs.groupby("cohort").size().to_dict() == {"heldout": 1918, "training": 10356}
    assert pairs.groupby("cohort").Regulated.sum().to_dict() == {"heldout": 118, "training": 471}
    pairs["cluster"] = cluster_positions(pairs)
    unique = pairs[CRE_KEY].drop_duplicates().reset_index(drop=True)
    unique["cre_id"] = [f"CRE{i:03d}" for i in range(len(unique))]
    pairs = pairs.merge(unique, on=CRE_KEY, validate="many_to_one")
    reference = Fasta(str(GENOME), rebuild=False)
    sequences = {}
    with (work / "results/all_cres.fa").open("w") as f:
        for row in unique.itertuples(index=False):
            assert 0 <= row.chromStart < row.chromEnd <= len(reference[row.chrom])
            sequence = str(reference[row.chrom][row.chromStart:row.chromEnd]).upper()
            sequences[row.cre_id] = sequence
            f.write(f">{row.cre_id}\n{sequence}\n")
    reference.close()
    return pairs, unique, sequences


def get_panel(work):
    panel = tab(work / "input/panel.tsv")
    meta = tab(DB_META, dtype={"medline": "string"})[["matrix_id", "type", "medline"]]
    meta = meta[meta.matrix_id.isin(panel.motif)].drop_duplicates()
    meta = meta.groupby("matrix_id", as_index=False).agg(
        lambda values: ";".join(sorted(set(values.dropna())))
    )
    panel = panel.merge(meta, left_on="motif", right_on="matrix_id", how="left", validate="one_to_one")
    assert panel["type"].notna().all()
    assert panel.tf.is_unique and panel.motif.is_unique
    for rep in (1, 2):
        exp = tab(NETWORK / f"resources_v2/prepared/K562.rep{rep}.genes.tsv").set_index("gene_id")
        assert exp.index.is_unique
        panel[f"tpm{rep}"] = panel.gene.map(exp.tpm)
    panel["expressed"] = panel.tpm1.ge(1) & panel.tpm2.ge(1)
    panel["in_vitro_profile"] = panel["type"].str.contains("SELEX|PBM", case=False, regex=True)
    panel.to_csv(work / "summary/panel_qc.tsv", sep="\t", index=False)
    return panel


def motif_scan(work, cres, sequences, panel):
    fimo = ["/usr/bin/singularity", "exec", "--cleanenv", "--bind", "/__vartfbridge__/mount:/__vartfbridge__/mount", str(CONTAINER), "fimo"]
    version = subprocess.check_output([*fimo, "--version"], text=True).strip()
    with (work / "results/fimo.tsv").open("w") as f:
        subprocess.run([*fimo, "--text", "--thresh", "1e-4", str(work / "input/motifs.meme"),
                        str(work / "results/all_cres.fa")], stdout=f, check=True)
    hits = tab(work / "results/fimo.tsv", comment="#").rename(columns={"sequence_name": "cre_id", "p-value": "pvalue"})
    assert hits.pvalue.gt(0).all() and hits.pvalue.le(1e-4).all()
    assert set(hits.motif_id).issubset(set(panel.motif))
    comp = str.maketrans("ACGT", "TGCA")
    for hit in hits.itertuples(index=False):
        seq = sequences[hit.cre_id][hit.start - 1:hit.stop]
        if hit.strand == "-":
            seq = seq.translate(comp)[::-1]
        assert seq == hit.matched_sequence.upper(), (hit.cre_id, hit.start, hit.stop)
    hits = hits.merge(cres, on="cre_id", validate="many_to_one")
    hits = hits.merge(panel[["tf", "motif", "expressed", "in_vitro_profile"]],
                      left_on="motif_id", right_on="motif", validate="many_to_one")
    hits["site_start"] = hits.chromStart + hits.start - 1
    hits["site_end"] = hits.chromStart + hits.stop
    hits["center"] = (hits.site_start + hits.site_end - 1) // 2
    assert hits.site_start.ge(hits.chromStart).all() and hits.site_end.le(hits.chromEnd).all()
    return hits, version


def assign(hits, index, panel_mode, branch, method):
    eligible = hits[hits.expressed]
    if panel_mode == "in_vitro":
        eligible = eligible[eligible.in_vitro_profile]
    inside = pd.Series(False, index=eligible.index)
    for chrom, group in eligible.groupby("chrom"):
        if chrom in index:
            starts, ends = index[chrom]
            centers = group.center.to_numpy()
            last = np.searchsorted(starts, centers, side="right") - 1
            inside.loc[group.index] = (last >= 0) & (ends[last] > centers)
    possible = eligible.loc[inside]
    best = possible[possible.pvalue.eq(possible.groupby("cre_id").pvalue.transform("min"))]
    result = best.sort_values(["site_start", "site_end", "strand"]).drop_duplicates("cre_id")
    result = result[["cre_id", "tf", "center", "pvalue"]].copy()
    result["status"] = "assigned"
    ties = best[best.groupby("cre_id").tf.transform("nunique").gt(1)]
    tied_tfs = ties.groupby("cre_id").tf.agg(lambda names: ";".join(sorted(set(names))))
    result["tied_TFs"] = result.cre_id.map(tied_tfs).fillna("")
    tied = result.tied_TFs.ne("")
    result.loc[tied, "status"] = "tied_TF"
    result.loc[tied, ["tf", "center"]] = None
    result["branch"], result["method"] = branch, method
    return result


def read_chip(work, panel, predictions):
    primary, summit = {}, {}
    for row in panel[panel.tf.isin(predictions.tf)].itertuples(index=False):
        file = work / "input/peaks" / f"{row.file_accession}.bed.gz"
        assert hashlib.md5(file.read_bytes()).hexdigest() == row.md5sum
        primary[row.tf] = index_bed(file)
        summit[row.tf] = index_bed(file, summit=True)
    return primary, summit


def evaluate_calls(work, pairs, picks, panel):
    primary, summit = read_chip(work, panel, picks)
    choices = picks.merge(pairs[["cre_id", *CRE_KEY]].drop_duplicates(),
                          on="cre_id", validate="many_to_one")
    def support(row):
        if row.status != "assigned":
            return (pd.NA,) * 3
        center = int(row.center)
        return (
            overlap(primary[row.tf], row.chrom, center, center + 1),
            overlap(primary[row.tf], row.chrom, row.chromStart, row.chromEnd),
            overlap(summit[row.tf], row.chrom, center, center + 1),
        )
    outcomes = pd.DataFrame((support(row) for row in choices.itertuples()), columns=OUTCOMES)
    choices[list(OUTCOMES)] = outcomes.astype("boolean")
    choices = choices.drop(columns=CRE_KEY)
    df = pd.concat([
        pairs.merge(choices[choices.branch.eq(branch) & choices.method.eq(method)], on="cre_id",
                    how="left", validate="many_to_one").assign(branch=branch, method=method)
        for branch in ("raw", "plus10", "raw_in_vitro") for method in METHODS
    ], ignore_index=True)
    df["status"] = df.status.fillna("no_eligible_hit")
    calls = df[df.status.eq("assigned")]
    assert calls[list(OUTCOMES)].notna().all().all()
    assert (calls.chip_summit100 <= calls.chip_at_motif).all() and (calls.chip_at_motif <= calls.chip_at_cre).all()
    df.to_csv(work / "results/pair_assignments.tsv.gz", sep="\t", index=False)
    return df


def stats(method, df, denom, comparison, endpoint):
    positives = int(df[endpoint].sum())
    return dict(method=method, comparison=comparison, endpoint=endpoint, denominator=denom,
                assignments=len(df), distinct_cres=df.cre_id.nunique(), supported=positives,
                coverage=len(df) / denom if denom else np.nan,
                support_rate=positives / len(df) if len(df) else np.nan,
                supported_per_eligible=positives / denom if denom else np.nan)


def paired_interval(a, b, endpoint):
    merged = a[["test_id", "cluster", endpoint]].merge(b[["test_id", endpoint]], on="test_id", suffixes=("_a", "_b"), validate="one_to_one")
    x = merged[f"{endpoint}_a"].astype(int)
    y = merged[f"{endpoint}_b"].astype(int)
    grouped = merged.assign(delta=x-y).groupby("cluster").delta.agg(["sum", "size"])
    n = len(grouped)
    lo = hi = np.nan
    if n >= 2:
        rng = np.random.default_rng(20261111)
        # Clusters with identical bootstrap contributions can share a multinomial bin.
        buckets = grouped.value_counts(sort=False)
        counts = rng.multinomial(n, buckets.to_numpy() / n, size=4000)
        boot = counts @ buckets.index.to_frame(index=False).to_numpy()
        lo, hi = np.quantile(boot[:, 0] / boot[:, 1], [.025, .975])
    return dict(n_pairs=len(merged), clusters=n, effect=(x-y).mean(), ci95_low=lo, ci95_high=hi,
                foodie_only=int(((x == 1) & (y == 0)).sum()), comparator_only=int(((x == 0) & (y == 1)).sum()))


def summarize(df, work):
    values, diffs, diagnostics = [], [], []
    for branch, branch_df in df.groupby("branch"):
        cohorts = {}
        for split, subset in (("combined", branch_df), *branch_df.groupby("cohort")):
            cohorts[f"{split}_all"] = subset
            cohorts[f"{split}_positive"] = subset[subset.Regulated]
            cohorts[f"{split}_nonpositive"] = subset[~subset.Regulated]
        cohorts["heldout_rE2G_positive_subset"] = branch_df[
            branch_df.cohort.eq("heldout") & branch_df.Regulated & branch_df.rE2G
        ]
        for cohort, frame in cohorts.items():
            denom = frame.test_id.nunique()
            called = {m: frame[frame.method.eq(m) & frame.status.eq("assigned")].copy() for m in METHODS}
            for method in METHODS:
                group = frame[frame.method.eq(method)]
                diagnostics.append(dict(branch=branch, cohort=cohort, method=method, **group.status.value_counts().to_dict()))
            same = set.intersection(*(set(called[m].test_id) for m in METHODS))
            budget = min(len(called[m]) for m in METHODS)
            for endpoint in OUTCOMES:
                for method, group in called.items():
                    rank = group.assign(tiebreak=[hashlib.sha256(f"{v}|20261111".encode()).hexdigest() for v in group.test_id])
                    sets = {"natural": group, "equal_budget": rank.sort_values(["pvalue", "tiebreak"]).head(budget),
                            "same_pairs_all_three": group[group.test_id.isin(same)]}
                    for comparison, selection in sets.items():
                        values.append(dict(branch=branch, cohort=cohort, **stats(method, selection, denom, comparison, endpoint)))
                for comparator in METHODS[:2]:
                    a, b = called[METHODS[2]], called[comparator]
                    common = set(a.test_id) & set(b.test_id)
                    for label, shared in (("same_pairs_pairwise", common), ("same_pairs_all_three", same)):
                        a_keep, b_keep = a[a.test_id.isin(shared)], b[b.test_id.isin(shared)]
                        if label == "same_pairs_pairwise":
                            for method, selection in ((METHODS[2], a_keep), (comparator, b_keep)):
                                comparison = f"{label}_vs_{comparator}"
                                values.append(dict(branch=branch, cohort=cohort, **stats(method, selection, denom, comparison, endpoint)))
                        diffs.append(dict(branch=branch, cohort=cohort, comparison=label, comparator=comparator,
                                          endpoint=endpoint, **paired_interval(a_keep, b_keep, endpoint)))
    for name, rows in (("coverage_support", values), ("paired_differences", diffs), ("assignment_diagnostics", diagnostics)):
        pd.DataFrame(rows).to_csv(work / "summary" / f"{name}.tsv", sep="\t", index=False)


def main(work):
    (work / "results").mkdir()
    (work / "summary").mkdir()
    pairs, cres, sequences = prepare_pairs(work)
    panel = get_panel(work)
    hits, version = motif_scan(work, cres, sequences, panel)
    assignments = []
    for branch, extension, panel_mode in (("raw", 0, "all"), ("plus10", 10, "all"), ("raw_in_vitro", 0, "in_vitro")):
        for method, path in zip(METHODS, (PEAK, DNASE, FOODIE)):
            index = index_bed(path, extension=extension if method != "DNase_peak" else 0)
            assignments.append(assign(hits, index, panel_mode, branch, method))
    picks = pd.concat(assignments, ignore_index=True)
    # Freeze assignments before opening any ChIP peak data.
    picks.to_csv(work / "results/pre_chip_assignments.tsv.gz", sep="\t", index=False)
    df = evaluate_calls(work, pairs, picks, panel)
    finalize(work, df, panel, len(hits), version)


def finalize(work, df, panel, motif_count, version):
    assert len(df) == 12274 * 3 * 3
    key = ["test_id", "branch", "method"]
    fields = ["status", "tf", "center", "pvalue", *OUTCOMES]
    previous = tab(PREVIOUS / "results/pair_assignments.tsv.gz", usecols=[*key, *fields]).set_index(key).sort_index()
    current = df[df.cohort.eq("heldout") & df.Regulated].set_index(key).sort_index()
    for col in fields:
        a, b = previous[col], current[col]
        pd.testing.assert_series_equal(a.isna(), b.isna())
        pd.testing.assert_series_equal(a[a.notna()], b[b.notna()], check_dtype=False)
    print("Reproduced original positive-only assignments and ChIP support.", flush=True)
    summarize(df, work)
    receipt = dict(pairs=df.test_id.nunique(), distinct_cres=df.cre_id.nunique(),
                   overlap_clusters=df.cluster.nunique(),
                   profile_count=len(panel), expressed_profiles=int(panel.expressed.sum()),
                   expressed_in_vitro=int((panel.expressed & panel.in_vitro_profile).sum()),
                   motif_hits=motif_count, fimo=version, previous_rows_verified=len(previous),
                   inputs={str(path): sha(path) for path in (CRISPR, PEAK, DNASE, FOODIE, DB_META,
                                                             work / "input/panel.tsv", work / "input/motifs.meme")})
    (work / "summary/receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2), flush=True)


def collect_existing(work):
    df = tab(work / "results/pair_assignments.tsv.gz")
    assert not df.duplicated(["test_id", "branch", "method"]).any()
    calls = df[df.status.eq("assigned")]
    assert calls[list(OUTCOMES)].notna().all().all()
    assert (calls.chip_summit100 <= calls.chip_at_motif).all() and (calls.chip_at_motif <= calls.chip_at_cre).all()
    panel = tab(work / "summary/panel_qc.tsv")
    with (work / "results/fimo.tsv").open() as handle:
        header = next(handle)
        assert header.startswith("motif_id\t")
        motif_count = sum(bool(line.strip()) and not line.startswith("#") for line in handle)
    fimo = ["/usr/bin/singularity", "exec", "--cleanenv", "--bind", "/__vartfbridge__/mount:/__vartfbridge__/mount", str(CONTAINER), "fimo"]
    finalize(work, df, panel, motif_count, subprocess.check_output([*fimo, "--version"], text=True).strip())


if __name__ == "__main__":
    work = Path(sys.argv[1])
    if "--collect-existing" in sys.argv[2:]:
        collect_existing(work)
    else:
        main(work)
