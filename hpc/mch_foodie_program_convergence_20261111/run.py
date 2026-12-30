"""Compare MCH locus-to-K562-program convergence on a shared matched gene null."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix, csr_matrix
from scipy.stats import false_discovery_control

ROOT = Path("/__vartfbridge__/work/varTFBridge")
LD = ROOT / "foodie_mch_allqc_ld_calibration_20261025/prepared/accessible_variants.tsv.gz"
CODING = ROOT / "mch_cre_ld_feasibility_20261102/noncoding/results/excluded_coding_snvs.tsv.gz"
NET = ROOT / "k562_eregulon_perturbseq_20261111"
OTA = ROOT / "foodie_ota_perturbseq_20261025"
PROGRAM = OTA / "program_mapping"
SPECTRA = OTA / "resources/raw/data/Perturbseq/cNMF/K562GW/cNMF_all.gene_spectra_score.k_60.dt_0_5.txt"
RNA = ROOT / "foodie_three_cell_20261020/resources_v2/prepared"
ANN = ROOT / "foodie_dnase_comparison_20261026/annotations"
PATHS = {
    "DNase_peak": ANN / "DNase_DHS.bed",
    "DNase_footprint": ANN / "DNaseFP_core.bed",
    "FOODIE": ROOT / "foodie_three_cell_20261020/input/K562_NDR_Called_Footprints.bed",
}
SOURCES = ROOT / "k562_top1_tf_crispr_all_20261111"
sys.path.insert(0, str(SOURCES))
from run import index_bed, overlap  # noqa: E402

SCHEMES = ("rE2G", *PATHS)
GENETICS = ("FINEMAP", "GCTB")
LABELS = [f"P{i}" for i in range(1, 61)]
HEME = LABELS.index("P40")
DRAWS = 4999
BINS = (5, 4, 3, 3)


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def save(frame, work, name):
    frame.to_csv(work / "summary" / f"{name}.tsv", sep="\t", index=False)


def gene_features(links):
    links = links.assign(log_distance=np.log1p(links["distanceToTSS.Feature"].abs()),
                         log_dnase=np.log1p(links["normalizedDNase_prom.Feature"]))
    links = links.sort_values("Score", ascending=False).drop_duplicates(["cre_id", "target"])
    features = links.groupby("target").agg(degree=("cre_id", "size"),
                                            log_distance=("log_distance", "median"),
                                            log_dnase=("log_dnase", "median"))
    for rep in (1, 2):
        tpm = read(RNA / f"K562.rep{rep}.genes.tsv").set_index("gene_id").tpm
        assert tpm.index.is_unique
        features[f"tpm{rep}"] = features.index.map(tpm)
    features["log_expression"] = np.log1p((features.tpm1 + features.tpm2) / 2)
    features["log_degree"] = np.log1p(features.degree)
    measured = read(SPECTRA, nrows=0).columns[1:].str.replace(r"\.\d+$", "", regex=True)
    assert len(measured) == 8248 and measured.is_unique
    features = features[features.index.isin(measured) & features.tpm1.ge(1) & features.tpm2.ge(1)].sort_index()
    cov = ["log_expression", "log_degree", "log_distance", "log_dnase"]
    assert features[cov].notna().all().all()
    bins = [pd.qcut(features[c], n, labels=False, duplicates="drop").astype(str) for c, n in zip(cov, BINS)]
    features["stratum"] = bins[0].str.cat(bins[1:], sep="|")
    return features, cov


def program_matrices(features):
    members = read(PROGRAM / "program_members_top300.tsv.gz")
    label = members[["program", "program_label"]].drop_duplicates().set_index("program").program_label
    assert "hemoglobin" in label["P40"].lower(), label["P40"]
    member = members[members["rank"].le(200)]
    regulation = read(PROGRAM / "all_gene_program_perturbations.tsv.gz",
                      usecols=["program", "gene_id", "q_all_gene_program_tests", "knockdown_beta"])
    # Restrict the regulator-label test to genes with a result for every program.
    tested = regulation[regulation.gene_id.isin(features.index)].dropna()
    complete = tested.groupby("gene_id").program.nunique().eq(60)
    measured_regulators = set(complete[complete].index)
    regulated = tested[tested.q_all_gene_program_tests.le(.05)]
    return label, {"member": member, "regulator": regulated}, measured_regulators


def matrix(labels, genes):
    coded = labels.assign(gene=genes.get_indexer(labels.gene_id), pid=pd.Index(LABELS).get_indexer(labels.program))
    coded = coded[coded.gene.ge(0) & coded.pid.ge(0)].drop_duplicates(["gene", "pid"])
    return csr_matrix((np.ones(len(coded), dtype=np.float32), (coded.gene, coded.pid)), shape=(len(genes), len(LABELS)))


def make_permutations(features):
    rng = np.random.default_rng(20261111)
    positions = np.tile(np.arange(len(features), dtype=np.int32), (DRAWS, 1))
    for _, group in features.reset_index().groupby("stratum"):
        j = group.index.to_numpy()
        if len(j) > 1:
            order = np.argsort(rng.random((DRAWS, len(j))), axis=1)
            positions[:, j] = j[order]
    return positions


def build_links(work, variants, released):
    regions = read(NET / "scan/regions.tsv")
    arrays = []
    for chrom, cre in regions.groupby("chrom"):
        var = variants[variants.chrom.eq(chrom)].sort_values("pos0")
        coords = var.pos0.to_numpy()
        lo = coords.searchsorted(cre.start.to_numpy(), side="left")
        hi = coords.searchsorted(cre.end.to_numpy(), side="left")
        counts = hi - lo
        if counts.sum():
            offsets = np.arange(counts.sum()) - np.repeat(np.cumsum(counts) - counts, counts)
            ids = np.repeat(lo, counts) + offsets
            arrays.append(pd.DataFrame({"variant_key": var.variant_key.to_numpy()[ids],
                                        "cre_id": np.repeat(cre.cre_id.to_numpy(), counts)}))
    matches = pd.concat(arrays, ignore_index=True)
    assert not matches.duplicated(["variant_key", "cre_id"]).any()
    matches = matches.merge(variants[["variant_key", "chrom", "pos0"]], on="variant_key", validate="many_to_one")
    tf = read(NET / "results/TF_CRE.tsv.gz")
    tf = tf[tf.branch.eq("raw")][["method", "cre_id"]].drop_duplicates()
    annotated = [matches.assign(annotation="rE2G")]
    for scheme, path in PATHS.items():
        hits = index_bed(path)
        pos = np.array([overlap(hits, r.chrom, r.pos0, r.pos0 + 1) for r in matches.itertuples()], dtype=bool)
        scan_method = "FOODIE_footprint" if scheme == "FOODIE" else scheme
        eligible_cres = set(tf.loc[tf.method.eq(scan_method), "cre_id"])
        kept = matches[pos].copy()
        kept["annotation"] = scheme
        annotated.append(kept)
        annotated.append(kept[kept.cre_id.isin(eligible_cres)].assign(annotation=f"{scheme}_CRE_motif"))
    links = pd.concat(annotated, ignore_index=True)
    targets = released[["cre_id", "target", "TargetGene", "Score", "start", "end"]].drop_duplicates()
    out = links.merge(targets, on="cre_id", validate="many_to_many")
    assert (out.start.le(out.pos0) & out.end.gt(out.pos0)).all()
    out.to_csv(work / "results/variant_CRE_gene.tsv.gz", sep="\t", index=False)
    return out


def weights(links, variants, genetics, threshold, genes):
    pip = f"{genetics}_eligible_pip"
    unit = f"locus_unit_r2_{threshold}"
    data = variants[variants[f"{genetics}_qc_eligible"]][["variant_key", pip, unit]].rename(columns={pip: "pip", unit: "ld"})
    assert data.pip.between(0, 1).all() and data.ld.notna().all()
    blocks = data.groupby("ld").pip.sum()
    zero_mass = int(blocks.eq(0).sum())
    blocks = blocks[blocks.gt(0)]
    merged = links[links.target.isin(genes)][["variant_key", "target"]].drop_duplicates().merge(data, on="variant_key", validate="many_to_one")
    merged = merged[merged.pip.gt(0)].copy()
    # Split a variant's mass over its distinct eligible genes before LD aggregation.
    merged["weight"] = merged.pip / merged.groupby("variant_key").target.transform("size") / merged.ld.map(blocks)
    mat = coo_matrix((merged.weight.to_numpy(), (blocks.index.get_indexer(merged.ld), genes.get_indexer(merged.target))),
                     shape=(len(blocks), len(genes))).tocsr()
    assert (np.asarray(mat.sum(axis=1)).ravel() <= 1 + 1e-9).all()
    return mat, blocks.index, len(data), zero_mass, merged


def calc(w, program, perms):
    obs = np.asarray(program.T @ w)
    null = (program.T @ w[perms].T).T
    p = (1 + (null >= obs[None, :] - 1e-12).sum(axis=0)) / (len(null) + 1)
    return obs, null, p


def main(work):
    (work / "results").mkdir()
    (work / "summary").mkdir()
    variants = read(LD)
    coding = set(read(CODING, usecols=["variant_key"]).variant_key)
    variants = variants[variants.K562_accessible & ~variants.oversized & ~variants.variant_key.isin(coding)].copy()
    assert len(variants) == 58492 and variants.variant_key.is_unique and variants.sequence_status.eq("scoreable").all()
    variants["chrom"] = "chr" + variants.hg38_chrom.astype(str)
    variants["pos0"] = variants.hg38_pos - 1
    for genetics in GENETICS:
        assert variants[f"{genetics}_eligible_pip"].notna().equals(variants[f"{genetics}_qc_eligible"])
    released = read(NET / "scan/links.tsv.gz")
    assert len(released) == 70197 and released.CellType.eq("K562").all() and not released.isSelfPromoter.any()
    features, covariates = gene_features(released)
    label, programs, regulator_genes = program_matrices(features)
    links = build_links(work, variants, released)
    print(f"Frozen MCH panel {len(variants)} variants and {len(links)} annotation–variant–CRE–gene rows", flush=True)
    rows, differences, units, diagnostics, coverage = [], [], [], [], []
    for role, program_rows in programs.items():
        bg = features if role == "member" else features[features.index.isin(regulator_genes)]
        P = matrix(program_rows, bg.index)
        perms = make_permutations(bg)
        h = P[:, HEME].toarray().ravel().astype(bool)
        strata = bg.groupby("stratum", sort=False).indices
        null_weight = np.zeros(len(bg))
        for ids in strata.values():
            null_weight[ids] = h[ids].mean()
        for col in covariates:
            a, b = bg[col][h].mean(), np.average(bg[col], weights=null_weight)
            diagnostics.append(dict(role=role, covariate=col, genes=len(bg), strata=len(strata),
                                    heme_genes=int(h.sum()), movable_heme_genes=int(sum(h[ids].sum() for ids in strata.values() if 0 < h[ids].sum() < len(ids))),
                                    observed_mean=a, expected_null_mean=b, smd=(a-b)/bg[col].std()))
        bg.to_csv(work / "results" / f"matched_background_{role}.tsv.gz", sep="\t")
        for genetic in GENETICS:
            for r2 in ("0.1", "0.2"):
                schemes = {a: weights(links[links.annotation.eq(a)], variants, genetic, r2, bg.index) for a in links.annotation.unique()}
                base, ids, denominator, zero, _ = schemes["rE2G"]
                dominant_scores = (base @ P[:, HEME]).toarray().ravel()
                dominant_idx = int(np.argmax(dominant_scores))
                available = {k: np.asarray(m.sum(axis=1)).ravel() for k, (m, _, _, _, _) in schemes.items()}
                common = np.logical_and.reduce([available[a] > 0 for a in PATHS])
                for scheme, (mat, blocks, n_variants, n_zero, edge) in schemes.items():
                    assert ids.equals(blocks) and n_variants == denominator and n_zero == zero
                    weights_by_ld = (mat @ P[:, HEME]).toarray().ravel()
                    local = edge[edge.target.isin(bg.index[h])]
                    high = local[local.pip.ge(.1)]
                    coverage.append(dict(role=role, genetics=genetic, r2=r2, annotation=scheme, qc_variants=denominator, zero_mass_units=zero,
                                         total_ld=len(ids), covered_ld=int((available[scheme] > 0).sum()), covered_variants=edge.variant_key.nunique(),
                                         heme_ld=int((weights_by_ld>0).sum()), heme_ld_PIP_ge_0_1=high.ld.nunique(),
                                         heme_genes=local.target.nunique(), heme_genes_PIP_ge_0_1=high.target.nunique()))
                    for j in np.flatnonzero(weights_by_ld):
                        units.append(dict(role=role, genetics=genetic, r2=r2, annotation=scheme, ld=ids[j],
                                          heme_weight=weights_by_ld[j], covered_weight=available[scheme][j],
                                          common_ld=bool(common[j]), is_removed=bool(j==dominant_idx)))
                settings = {"all_LD": np.ones(len(ids), bool), "common_LD": common}
                for region, active in settings.items():
                    if not active.any():
                        continue
                    local_dominant = int(np.argmax(np.where(active, dominant_scores, -1)))
                    foodie_contrib = (schemes["FOODIE"][0] @ P[:, HEME]).toarray().ravel()
                    foodie_dominant = int(np.argmax(np.where(active, foodie_contrib, -1)))
                    for removal in ("full", "drop_dominant", "drop_FOODIE_dominant"):
                        mask = active.copy()
                        removed = None
                        if removal != "full":
                            removed = local_dominant if removal == "drop_dominant" else foodie_dominant
                            mask[removed] = False
                        observed = {}
                        for scheme, (mat, _, _, _, _) in schemes.items():
                            w = np.asarray(mat[mask].sum(axis=0)).ravel()
                            mass = w.sum()
                            if mass == 0:
                                continue
                            obs, null, p = calc(w / mass, P, perms)
                            observed[scheme] = (obs, null)
                            q = false_discovery_control(p)
                            for i, program_id in enumerate(LABELS):
                                rows.append(dict(role=role, genetics=genetic, r2=r2, scope=region, removal=removal, annotation=scheme,
                                                 program=program_id, label=label[program_id], ld_scope=int(mask.sum()),
                                                 removed_ld=ids[removed] if removed is not None else "",
                                                 total_weight=mass, program_weight=obs[i]*mass, observed_share=obs[i],
                                                 null_share=null[:,i].mean(), fold=obs[i]/null[:,i].mean() if null[:,i].mean()>0 else np.nan,
                                                 p=p[i], q_60=q[i] if len(LABELS)==60 else np.nan))
                        if "FOODIE" in observed:
                            a, an = observed["FOODIE"]
                            for comparator in ("DNase_peak", "DNase_footprint"):
                                if comparator in observed:
                                    b, bn = observed[comparator]
                                    dif = a[HEME] - b[HEME]
                                    null_dif = an[:,HEME] - bn[:,HEME]
                                    pt = (1 + (null_dif>=dif-1e-12).sum()) / (len(null_dif)+1)
                                    differences.append(dict(role=role, genetics=genetic, r2=r2, scope=region, removal=removal,
                                                            comparator=comparator, difference=dif, expected_difference=null_dif.mean(),
                                                            paired_p_greater=pt))
                print(role, genetic, r2, "common units", common.sum(), flush=True)
    for name, frame in (("program_tests", rows), ("foodie_comparison", differences), ("heme_locus_weights", units),
                        ("matching_qc", diagnostics), ("coverage", coverage)):
        save(pd.DataFrame(frame), work, name)
    receipt = {"variants": len(variants), "gene_background": len(features), "permutations": DRAWS,
               "programs_tested": len(LABELS), "requested_match_bins": BINS,
               "input_sha256": {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in
               [LD, CODING, NET/"scan/links.tsv.gz", NET/"results/TF_CRE.tsv.gz", SPECTRA,
                PROGRAM/"program_members_top300.tsv.gz", PROGRAM/"all_gene_program_perturbations.tsv.gz", *PATHS.values()]}}
    (work / "summary/receipt.json").write_text(json.dumps(receipt, indent=2)+"\n")


if __name__ == "__main__":
    if "--tight-p40" in sys.argv[2:]:
        LABELS, HEME, BINS = ["P40"], 0, (10, 8, 4, 4)
    main(Path(sys.argv[1]))
