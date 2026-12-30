"""Compare three K562 eRegulon annotations at equal tested target counts."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

ROOT = Path("/__vartfbridge__/work/varTFBridge")
OTA = ROOT / "foodie_ota_perturbseq_20261025"
RAW = OTA / "resources/raw"
MATRIX = RAW / "data/Perturbseq/geneLevel/K562GW"
NETWORK = ROOT / "foodie_three_cell_20261020"
ANNOTATION = ROOT / "foodie_dnase_comparison_20261026/annotations"
PREVIOUS = ROOT / "k562_top1_tf_crispr_all_20261111"
# Reuse the audited interval loader, including half-open and extension semantics.
sys.path.insert(0, str(PREVIOUS))
from run import index_bed  # noqa: E402

PATHS = {
    "DNase_peak": ANNOTATION / "DNase_DHS.bed",
    "DNase_footprint": ANNOTATION / "DNaseFP_core.bed",
    "FOODIE_footprint": NETWORK / "input/K562_NDR_Called_Footprints.bed",
}
METHODS = tuple(PATHS)
PAIR = ["tf", "target"]
PVAL = MATRIX / "limma_P_sum.txt"
EFFECT = MATRIX / "limma_logFC_sum.txt"
IDMAP = RAW / "data/gencode_v41_gname_gid_ALL_sorted_onlyID"
SHA = {
    PVAL: "f472482f7431c878ff90cb91cec7fce7970edf509a5b0142cb4c2b23fe8af1f9",
    EFFECT: "51d7979ee53812b47421d2715d8fc9b2c6b2085dda6c7d2d6542871e588924df",
}
OUTPUT_NAMES = ("per_tf", "summary_metrics", "paired_differences", "pairwise_common_budget")


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def stable(ids):
    return ids.astype(str).str.replace(r"\.\d+$", "", regex=True)


def matrix_data(work, panel):
    for path, digest in SHA.items():
        assert sha(path) == digest, path
    genes = read(IDMAP, header=None, names=["gene", "symbol"], dtype=str).drop_duplicates()
    genes["gene"] = stable(genes.gene)
    genes = genes.drop_duplicates()
    genes = genes[genes.groupby("gene").symbol.transform("nunique").eq(1) &
                  genes.groupby("symbol").gene.transform("nunique").eq(1)]
    aliases = genes.set_index("gene").symbol
    header = read(PVAL, nrows=0).columns.tolist()
    assert header == read(EFFECT, nrows=0).columns.tolist() and header[0] == "GENE"
    panel["matrix_symbol"] = panel.gene.map(aliases)
    panel["perturbed"] = panel.matrix_symbol.isin(header[1:]) & panel.expressed
    usecols = ["GENE", *panel.loc[panel.perturbed, "matrix_symbol"]]
    p = read(PVAL, usecols=usecols, index_col=0)
    effect = read(EFFECT, usecols=usecols, index_col=0)
    p.index, effect.index = stable(p.index), stable(effect.index)
    assert len(p) == 8248 and p.index.is_unique and p.index.equals(effect.index)
    assert p.columns.equals(effect.columns)
    parts = []
    panel["self_log2FC"] = np.nan
    panel["self_p"] = np.nan
    for row in panel[panel.perturbed].itertuples():
        pp, ee = p[row.matrix_symbol], effect[row.matrix_symbol]
        if row.gene in p.index:
            panel.loc[row.Index, ["self_log2FC", "self_p"]] = [ee[row.gene], pp[row.gene]]
        valid = pp.notna() & ee.notna() & np.isfinite(pp) & np.isfinite(ee) & (p.index != row.gene)
        assert pp[valid].between(0, 1).all()
        parts.append(pd.DataFrame({
            "tf": row.tf, "target": p.index[valid], "p": pp[valid].to_numpy(),
            "log2FC": ee[valid].to_numpy(), "q_tf": false_discovery_control(pp[valid].to_numpy()),
        }))
    measured = pd.concat(parts, ignore_index=True)
    assert not measured.duplicated(PAIR).any()
    measured["q_global"] = false_discovery_control(measured.p.to_numpy())
    panel["self_kd_qc"] = panel.self_log2FC.le(-0.5) & panel.self_p.le(.05)
    measured.to_csv(work / "results/measured_TF_gene.tsv.gz", sep="\t", index=False)
    panel.to_csv(work / "summary/panel_qc.tsv", sep="\t", index=False)
    return measured


def mask_sites(hits, index):
    present = pd.Series(False, index=hits.index)
    for chrom, part in hits.groupby("chrom"):
        if chrom not in index:
            continue
        starts, ends = index[chrom]
        centers = part.center.to_numpy()
        idx = np.searchsorted(starts, centers, side="right") - 1
        present.loc[part.index] = (idx >= 0) & (ends[idx] > centers)
    return present


def scan_edges(work, panel):
    regions = read(work / "scan/regions.tsv").rename(columns={"start": "cre_start", "end": "cre_end"})
    assert regions.cre_id.is_unique
    motif_tfs = panel[panel.expressed].set_index("motif").tf
    indexes = {}
    for branch, delta in (("raw", 0), ("plus10", 10)):
        for method, path in PATHS.items():
            indexes[branch, method] = index_bed(path, extension=delta if method != "DNase_peak" else 0)
    outputs, scan_audit, seen_cre = [], [], set()
    for shard in range(16):
        with (work / f"scan/{shard:02d}.fa").open() as fasta:
            sequences = {}
            for header in fasta:
                assert header.startswith(">")
                sequences[header[1:].strip()] = next(fasta).strip()
        assert not (seen_cre & set(sequences))
        seen_cre.update(sequences)
        hits = read(work / f"scan/{shard:02d}.tsv", comment="#").rename(columns={"sequence_name": "cre_id", "p-value": "pvalue"})
        assert set(hits.cre_id).issubset(sequences) and hits.pvalue.gt(0).all() and hits.pvalue.le(1e-4).all()
        assert hits.motif_id.isin(panel.motif).all()
        comp = str.maketrans("ACGT", "TGCA")
        for hit in hits.itertuples(index=False):
            seq = sequences[hit.cre_id][hit.start-1:hit.stop]
            if hit.strand == "-":
                seq = seq.translate(comp)[::-1]
            assert seq == hit.matched_sequence.upper()
        scan_audit.append(dict(shard=shard, cres=len(sequences), fimo_hits=len(hits)))
        hits["tf"] = hits.motif_id.map(motif_tfs)
        hits = hits[hits.tf.notna()].merge(regions, on="cre_id", validate="many_to_one")
        assert (hits.start.ge(1) & hits.stop.le(hits.cre_end - hits.cre_start)).all()
        hits["center"] = hits.cre_start + (hits.start - 1 + hits.stop - 1) // 2
        for (branch, method), index in indexes.items():
            loc = hits[mask_sites(hits, index)][["cre_id", "tf", "pvalue"]]
            best = loc.groupby(["cre_id", "tf"], as_index=False).pvalue.min()
            best["branch"], best["method"] = branch, method
            outputs.append(best)
            if branch == "raw":
                top = best[best.pvalue.eq(best.groupby("cre_id").pvalue.transform("min"))].copy()
                top = top[~top.duplicated("cre_id", keep=False)]
                top["branch"] = "raw_top1"
                outputs.append(top)
        print(f"Audited scan shard {shard:02d}", flush=True)
    assert seen_cre == set(regions.cre_id)
    edges = pd.concat(outputs, ignore_index=True)
    assert not edges.duplicated(["branch", "method", "cre_id", "tf"]).any()
    pd.DataFrame(scan_audit).to_csv(work / "summary/scan_qc.tsv", sep="\t", index=False)
    edges.to_csv(work / "results/TF_CRE.tsv.gz", sep="\t", index=False)
    return edges


def ranking(work, edges, panel, measured):
    source = read(work / "scan/links.tsv.gz", usecols=["cre_id", "target", "Score"])
    source = source.groupby(["cre_id", "target"], as_index=False).Score.max()
    assert source.Score.between(0, 1).all()
    parts = []
    for (branch, method), subset in edges.groupby(["branch", "method"]):
        linked = subset.merge(source, on="cre_id", validate="many_to_many")
        assert linked.target.notna().all()
        linked = linked.merge(panel[["tf", "gene"]], on="tf", validate="many_to_one")
        linked = linked[linked.target.ne(linked.gene)]
        order = linked.sort_values(["Score", "pvalue", "cre_id"], ascending=[False, True, True])
        score_first = order.drop_duplicates(PAIR).rename(columns={"cre_id": "best_CRE", "Score": "score", "pvalue": "motif_p"})
        order_motif = linked.sort_values(["pvalue", "Score", "cre_id"], ascending=[True, False, True])
        best_motif = order_motif.drop_duplicates(PAIR)[PAIR+["cre_id", "Score", "pvalue"]].rename(
            columns={"cre_id": "best_motif_CRE", "Score": "best_motif_link_score", "pvalue": "best_motif_p"})
        pairs = score_first[["branch", "method", *PAIR, "score", "motif_p", "best_CRE"]].merge(
            best_motif, on=PAIR, validate="one_to_one")
        parts.append(pairs)
    ranked = pd.concat(parts, ignore_index=True)
    assert not ranked.duplicated(["branch", "method", *PAIR]).any()
    ranked = ranked.merge(measured, on=PAIR, how="left", validate="many_to_one")
    target_expr = []
    for rep in (1, 2):
        e = read(NETWORK / f"resources_v2/prepared/K562.rep{rep}.genes.tsv").set_index("gene_id").tpm
        assert e.index.is_unique
        target_expr.append(ranked.target.map(e).ge(1))
    ranked["target_expressed"] = target_expr[0] & target_expr[1]
    ranked["measured"] = ranked.p.notna()
    ranked["eligible"] = ranked.measured & ranked.target_expressed
    ranked.to_csv(work / "results/TF_gene_ranked.tsv.gz", sep="\t", index=False)
    coverage = ranked.groupby(["branch", "method", "tf"]).agg(
        predicted=("target", "size"), measured=("measured", "sum"), eligible=("eligible", "sum"),
    ).reset_index()
    coverage.to_csv(work / "summary/target_coverage.tsv", sep="\t", index=False)
    return ranked


def per_tf_comparison(ranked, measured, panel):
    eligible = ranked[ranked.eligible]
    all_response = measured.assign(hit=measured.q_tf.le(.05)).groupby("tf").hit.sum()
    rows, pairwise = [], []
    for branch, data in eligible.groupby("branch"):
        for tf, subset in data.groupby("tf"):
            groups = {method: subset[subset.method.eq(method)] for method in METHODS}
            scores = {
                "re2g_first": ["score", "motif_p", "target"],
                "motif_first": ["best_motif_p", "best_motif_link_score", "target"],
            }
            max_k = min(map(len, groups.values()))
            ordered = {m: g.sort_values(scores["re2g_first"], ascending=[False, True, True]) for m, g in groups.items()}
            for comp in METHODS[:2]:
                k_pair = min(len(ordered[comp]), len(ordered[METHODS[2]]))
                if k_pair >= 10:
                    a, b = ordered[METHODS[2]].head(k_pair), ordered[comp].head(k_pair)
                    pairwise.append(dict(branch=branch, tf=tf, comparator=comp, k=k_pair,
                                         foodie_hits=int(a.q_tf.le(.05).sum()), comparator_hits=int(b.q_tf.le(.05).sum())))
            if max_k == 0:
                continue
            budgets = {"common_ge1": max_k}
            if max_k >= 10:
                budgets["common_ge10"] = max_k
            for k in (25, 50, 100):
                if max_k >= k:
                    budgets[f"top{k}"] = k
            for rank, cols in scores.items():
                for method, group in groups.items():
                    order = ordered[method] if rank == "re2g_first" else group.sort_values(cols, ascending=[True, False, True])
                    for budget, k in budgets.items():
                        sel = order.head(k)
                        positive = sel.q_tf.le(.05)
                        significant = sel[positive]
                        rows.append(dict(branch=branch, rank=rank, budget=budget, tf=tf,
                                         method=method, k=k, measured_available=len(group),
                                         significant=int(positive.sum()), significant_global=int(sel.q_global.le(.05).sum()),
                                         decrease=int(significant.log2FC.lt(0).sum()),
                                         increase=int(significant.log2FC.gt(0).sum()),
                                         median_abs_log2FC_significant=significant.log2FC.abs().median(),
                                         response_all_tested=int(all_response[tf])))
    detail = pd.DataFrame(rows).merge(panel[["tf", "self_kd_qc"]], on="tf", validate="many_to_one")
    assert (detail.groupby(["branch", "rank", "budget", "tf"]).k.nunique() == 1).all()
    assert not detail.duplicated(["branch", "rank", "budget", "tf", "method"]).any()
    return detail, pd.DataFrame(pairwise)


def compare_methods(detail):
    metrics, diffs = [], []
    for subset, source in (("all_tested_TFs", detail), ("self_KD_QC", detail[detail.self_kd_qc])):
        for keys, frame in source.groupby(["branch", "rank", "budget"]):
            basis = dict(zip(["branch", "rank", "budget"], keys), subset=subset)
            for label in ("significant", "significant_global"):
                score = frame.assign(proportion=frame[label] / frame.k)
                for method, group in score.groupby("method"):
                    n = group[label].sum()
                    metrics.append(dict(**basis, fdr=label, method=method, tfs=len(group),
                                        tested_targets=int(group.k.sum()), responsive_targets=int(n),
                                        micro_hit_rate=n / group.k.sum(), macro_hit_rate=group.proportion.mean(),
                                        tfs_with_hit=int(group[label].gt(0).sum()),
                                        up_tf_gene=int(group.increase.sum()) if label == "significant" else None,
                                        down_tf_gene=int(group.decrease.sum()) if label == "significant" else None))
                rates = score.pivot(index="tf", columns="method", values="proportion")
                for method in METHODS[:2]:
                    delta = (rates[METHODS[2]] - rates[method]).to_numpy()
                    lo = hi = np.nan
                    if len(delta) > 1:
                        rng = np.random.default_rng(20261111)
                        lo, hi = np.quantile(rng.choice(delta, (6000, len(delta)), replace=True).mean(axis=1), [.025, .975])
                    diffs.append(dict(**basis, fdr=label, comparator=method, tfs=len(delta),
                                      macro_difference=delta.mean(), ci95_low=lo, ci95_high=hi,
                                      foodie_wins=int((delta > 0).sum()), comparator_wins=int((delta < 0).sum()),
                                      ties=int((delta == 0).sum())))
    return pd.DataFrame(metrics), pd.DataFrame(diffs)


def main(work):
    (work / "results").mkdir()
    (work / "summary").mkdir()
    panel = read(PREVIOUS / "summary/panel_qc.tsv")
    assert panel.expressed.sum() == 93 and panel.tf.is_unique
    assert sha(work / "input/motifs.meme") == "019aa034768b6e8fc499c61a8a9e41b6dbdf02607150556c0e894019e600ee7e"
    measured = matrix_data(work, panel)
    print(f"Verified {panel.perturbed.sum()} expressed and perturbed TFs", flush=True)
    edges = scan_edges(work, panel)
    ranked = ranking(work, edges, panel, measured)
    detail, pairwise = per_tf_comparison(ranked, measured, panel)
    metrics, diffs = compare_methods(detail)
    for name, frame in zip(OUTPUT_NAMES, (detail, metrics, diffs, pairwise)):
        frame.to_csv(work / "summary" / f"{name}.tsv", sep="\t", index=False)
    previous = json.loads((PREVIOUS / "summary/receipt.json").read_text())
    for path in PATHS.values():
        assert sha(path) == previous["inputs"][str(path)]
    receipt = {
        "candidate_TFs": int(panel.expressed.sum()), "assayed_TFs": int(panel.perturbed.sum()),
        "self_KD_QC_TFs": int(panel.self_kd_qc.sum()), "tested_nonself_TF_gene": len(measured),
        "tested_genes_source": 8248, "ranked_TF_gene_rows_all_branches": len(ranked),
        "verified_matrices_sha256": {str(k): v for k, v in SHA.items()},
        "input_sha256": {str(p): sha(p) for p in (*PATHS.values(), IDMAP, PREVIOUS / "summary/panel_qc.tsv",
                                                  work / "scan/links.tsv.gz", work / "input/motifs.meme")},
        "historical_outputs_changed": False,
    }
    (work / "summary/receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("work", type=Path)
    main(parser.parse_args().work)
