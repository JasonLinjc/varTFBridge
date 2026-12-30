#!/usr/bin/env python3
"""Frozen-input, descriptive FOODIE/DNase comparison across 14 traits.

The universe is the full regional fine-mapping panel, not FOODIE overlaps.
PIPs, missingness, method QC, and ordinary/oversized scopes stay separate.
"""

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_motif_perturbation_pilot import COLS, QC_FLAGS


ERYTHROID_TRAITS = ("HC", "HP", "RBC", "MCH", "MCHC", "MCV", "RBCDW", "MSCV", "MRV", "IRF", "RC", "RP", "HLDRC", "HLSRP")
ANNOTATIONS = ("FOODIE_core", "DNaseFP_core", "FOODIE_10", "DNaseFP_10", "DNase_DHS")
SCOPES = ("ordinary", "oversized", "all")
METHODS = {"FINEMAP": "finemap_pip", "GCTB": "gctb_PIP"}


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for data in iter(lambda: handle.read(2**20), b""):
            h.update(data)
    return h.hexdigest()


def dump(path, data):
    Path(path).write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n")


class BedIndex:
    """Merged half-open BED union with vectorized overlap and containing bounds."""

    def __init__(self, path, extend=0, sizes=None):
        raw = defaultdict(list)
        with Path(path).open() as handle:
            for line in handle:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                c, s, e = line.split()[:3]
                if c not in {"chr" + str(i) for i in range(1, 23)}:
                    continue
                s, e = int(s), int(e)
                assert 0 <= s < e
                if sizes:
                    assert e <= sizes[c]
                raw[c].append((max(0, s - extend), min(sizes[c], e + extend) if sizes else e + extend))
        self.data = {}
        for c, values in raw.items():
            merged = []
            for s, e in sorted(values):
                if merged and s <= merged[-1][1]:
                    merged[-1][1] = max(e, merged[-1][1])
                else:
                    merged.append([s, e])
            self.data[c] = np.array(merged, dtype=np.int64)

    def overlap(self, chrom, start, end):
        start, end = np.asarray(start), np.asarray(end)
        a = self.data.get(chrom)
        if a is None:
            return np.zeros(len(start), dtype=bool)
        i = np.searchsorted(a[:, 0], end, side="left") - 1
        return (i >= 0) & (a[np.maximum(i, 0), 1] > start)

    def bounds(self, chrom, point):
        a = self.data.get(chrom)
        if a is None:
            return None
        i = np.searchsorted(a[:, 0], point, side="right") - 1
        return tuple(a[i]) if i >= 0 and point < a[i, 1] else None

    def write(self, path):
        with Path(path).open("w") as h:
            for c in sorted(self.data, key=lambda x: int(x[3:])):
                for s, e in self.data[c]:
                    h.write(f"{c}\t{s}\t{e}\n")

    @property
    def bp(self):
        return sum(int((a[:, 1] - a[:, 0]).sum()) for a in self.data.values())


def qc_pips(d, saturated):
    required_flags = ["normalized_duplicate_key", "finemap_duplicate_key", "low_ld_mac_lt20", "oversized"] + QC_FLAGS
    for col in required_flags:
        assert d[col].isin(["True", "False"]).all(), col
    common = d.reference_status.eq("reference_validated_normalized") & d.variant_key.ne("")
    common &= d.normalized_duplicate_key.eq("False") & d.finemap_duplicate_key.eq("False")
    common &= d.low_ld_mac_lt20.eq("False")
    result = {}
    for method, col in METHODS.items():
        pip = pd.to_numeric(d[col], errors="coerce")
        mask = common & pip.between(0, 1)
        if method == "FINEMAP":
            mask &= ~d.locus_id.isin(saturated)
        else:
            mask &= d.gctb_match_status.eq("exact_hg38_allele_pair")
            for flag in QC_FLAGS:
                mask &= d[flag].eq("False")
        result[method] = pip.where(mask)
    return common, result


def classify(foodie, dnase):
    return np.select([foodie & dnase, foodie & ~dnase, ~foodie & dnase],
                     ["both", "FOODIE_only", "DNaseFP_only"], default="neither")


def prepare(args):
    args.run.mkdir(parents=True, exist_ok=False)
    for name in ("annotations", "traits", "code", "logs", "summary"):
        (args.run / name).mkdir()
    root = args.ldsc
    sizes = dict((c, int(n)) for c, n in (line.split() for line in args.sizes.read_text().splitlines()))
    source = {
        "FOODIE_core": root / "beds/FOODIE260818/FOODIE260818.K562.FOODIE.FPraw.hg38.bed3",
        "DNaseFP_core": root / "beds/DNASEFP29/DNASEFP29.K562.DNaseFP.ENCFF771QAQ.hg38.bed3",
        "DNase_DHS": root / "beds/K562METHOD29EXT10/K562METHOD29EXT10.K562.DNase.hg38.bed3",
    }
    manifest = {}
    indexes = {}
    for name in ANNOTATIONS:
        core = name.replace("_10", "_core")
        path = source[core]
        idx = BedIndex(path, extend=10 if name.endswith("_10") else 0, sizes=sizes)
        dest = args.run / "annotations" / f"{name}.bed"
        idx.write(dest)
        indexes[name] = idx
        manifest[name] = dict(source=str(path), source_sha256=sha(path), path=str(dest),
                              sha256=sha(dest), intervals=sum(map(len, idx.data.values())), bp=idx.bp,
                              extension=10 if name.endswith("_10") else 0)
    # Check +10 against the existing LDSC annotations as interval sets.
    for name, old in (
        ("DNaseFP_10", root / "beds/K562METHOD29EXT10/K562METHOD29EXT10.K562.DNaseFP10.hg38.bed3"),
        ("FOODIE_10", root / "beds/FOODIE260818EXT1020/FOODIE260818EXT1020.K562.FOODIE.FP10.hg38.bed3"),
    ):
        existing = BedIndex(old)
        assert set(existing.data) == set(indexes[name].data)
        for c in existing.data:
            np.testing.assert_array_equal(existing.data[c], indexes[name].data[c])
        manifest[name]["existing_10bp_union_identical"] = True
    dump(args.run / "annotation_manifest.json", manifest)
    dump(args.run / "design.json", dict(
        traits=list(ERYTHROID_TRAITS), cell="K562", genome="hg38",
        primary="SNVs; ordinary regions; core footprints; fixed regional fine-mapping universe",
        sensitivity="10bp extended footprints; oversized regions; REF-span overlap for all variant types",
        screen="QC-valid FINEMAP>=0.1 or GCTB>=0.1; PIPs kept separate",
        strong="one same-trait method>=0.9 OR both same-trait methods>=0.5; descriptive existing rule",
        comparison="Both/FOODIE-only/DNaseFP-only/neither; DHS is a separate broad annotation",
        independence="Shared GWAS/LD, DNase-only rE2G and AI training provenance must be retained",
        exclusions="No new fine-mapping, no new AI training/inference, no new causal or enrichment P-values",
    ))


def project(args):
    out = args.run / "traits" / args.trait
    out.mkdir(exist_ok=False)
    indexes = {name: BedIndex(args.run / "annotations" / f"{name}.bed") for name in ANNOTATIONS}
    source = args.panel / "traits" / args.trait
    loci = pd.read_csv(source / "locus_qc.tsv", sep="\t", dtype=str, keep_default_na=False)
    saturated = set(loci.loc[loci.kmax10_saturation_screen.eq("True"), "locus_id"])
    accum = defaultdict(lambda: dict(variants=0, pip_mass=0., ge01=0, ge05=0, ge09=0, loci=set(), high_loci=set()))
    selected, counts = [], defaultdict(int)
    for d in pd.read_csv(source / "finemap_gctb_all.tsv.gz", sep="\t", dtype=str,
                         keep_default_na=False, usecols=COLS, chunksize=100000):
        counts["input_rows"] += len(d)
        common, pips = qc_pips(d, saturated)
        counts["common_qc_rows"] += int(common.sum())
        for m in METHODS:
            d[m + "_qc_pip"] = pips[m]
        d = d.loc[common].copy()
        d["is_snv"] = d.ref.isin(list("ACGT")) & d.alt.isin(list("ACGT")) & d.ref.ne(d.alt)
        for name in ANNOTATIONS:
            d[name] = False
        for c, g in d.groupby("hg38_chrom"):
            s = g.hg38_pos.astype(int).to_numpy() - 1
            e = s + g.ref.str.len().to_numpy()
            for name, idx in indexes.items():
                d.loc[g.index, name] = idx.overlap("chr" + c.removeprefix("chr"), s, e)
        for suffix in ("core", "10"):
            d["group_" + suffix] = classify(d["FOODIE_" + suffix], d["DNaseFP_" + suffix])
        screen = d.FINEMAP_qc_pip.ge(.1) | d.GCTB_qc_pip.ge(.1)
        # Retain high-PIP variants even outside all annotations as a denominator/control universe.
        selected.append(d.loc[screen].copy())
        for scope in SCOPES:
            scope_mask = pd.Series(True, index=d.index) if scope == "all" else d.oversized.eq(str(scope == "oversized"))
            for kind in ("SNV", "all_REF_span"):
                type_mask = d.is_snv if kind == "SNV" else pd.Series(True, index=d.index)
                for method in METHODS:
                    eligible = scope_mask & type_mask & d[method + "_qc_pip"].notna()
                    masks = {"universe": eligible}
                    masks.update({name: eligible & d[name] for name in ANNOTATIONS})
                    for suffix in ("core", "10"):
                        for group in ("both", "FOODIE_only", "DNaseFP_only", "neither"):
                            masks[f"{suffix}:{group}"] = eligible & d["group_" + suffix].eq(group)
                    for name, mask in masks.items():
                        sub = d.loc[mask]
                        p = sub[method + "_qc_pip"]
                        a = accum[scope, kind, method, name]
                        a["variants"] += len(sub)
                        a["pip_mass"] += float(p.sum())
                        a["loci"].update(sub.locus_id)
                        a["high_loci"].update(sub.loc[p.ge(.1), "locus_id"])
                        for threshold, col in ((.1, "ge01"), (.5, "ge05"), (.9, "ge09")):
                            a[col] += int(p.ge(threshold).sum())
    data = pd.concat(selected, ignore_index=True)
    assert data.variant_key.is_unique
    data.to_csv(out / "selected_variants.tsv.gz", sep="\t", index=False)
    rows = []
    for (scope, kind, method, name), value in accum.items():
        den = accum[scope, kind, method, "universe"]
        row = dict(trait=args.trait, scope=scope, variant_type=kind, method=method, annotation=name,
                   **{k: len(v) if isinstance(v, set) else v for k, v in value.items()})
        row["fraction_variants"] = row["variants"] / den["variants"] if den["variants"] else np.nan
        row["fraction_pip_mass"] = row["pip_mass"] / den["pip_mass"] if den["pip_mass"] else np.nan
        rows.append(row)
    summary = pd.DataFrame(rows)
    for keys, g in summary.groupby(["scope", "variant_type", "method"]):
        for suffix in ("core", "10"):
            part = g.loc[g.annotation.str.startswith(suffix + ":")]
            universe = g.loc[g.annotation.eq("universe")].iloc[0]
            assert part.variants.sum() == universe.variants
            np.testing.assert_allclose(part.pip_mass.sum(), universe.pip_mass, atol=1e-8)
    summary.to_csv(out / "coverage.tsv", sep="\t", index=False)
    # Regression check against the previous full K562 FOODIE projection, independently selected here.
    previous = args.base / "foodie_erythroid14_projection_20261022/projection" / args.trait / "variant_network_projection.tsv.gz"
    prev = pd.read_csv(previous, sep="\t", dtype=str, keep_default_na=False)
    prev = prev.loc[prev.cell.eq("K562")]
    pf = pd.to_numeric(prev.finemap_pip, errors="coerce").where(prev.finemap_qc_screen.eq("True"))
    pg = pd.to_numeric(prev.gctb_PIP, errors="coerce").where(prev.gctb_qc_screen.eq("True"))
    expected = set(prev.loc[pf.ge(.1) | pg.ge(.1), "variant_key"])
    actual = set(data.loc[data.FOODIE_core, "variant_key"])
    assert actual == expected, (len(actual - expected), len(expected - actual))
    dump(out / "COMPLETE.json", dict(status="passed", trait=args.trait, counts=dict(counts),
         selected_variants=len(data), previous_FOODIE_selected_identical=len(expected),
         input_sha256=sha(source / "finemap_gctb_all.tsv.gz"), locus_qc_sha256=sha(source / "locus_qc.tsv"),
         selected_sha256=sha(out / "selected_variants.tsv.gz"), coverage_sha256=sha(out / "coverage.tsv")))
    print(json.dumps(dict(trait=args.trait, selected=len(data), FOODIE=len(expected))), flush=True)


def collect(args):
    receipts = {t: json.loads((args.run / "traits" / t / "COMPLETE.json").read_text()) for t in ERYTHROID_TRAITS}
    assert all(r["status"] == "passed" for r in receipts.values())
    coverage = pd.concat([pd.read_csv(args.run / "traits" / t / "coverage.tsv", sep="\t") for t in ERYTHROID_TRAITS])
    coverage.to_csv(args.run / "summary/coverage_14traits.tsv", sep="\t", index=False)
    parts = []
    for t in ERYTHROID_TRAITS:
        p = args.run / "traits" / t / "selected_variants.tsv.gz"
        assert sha(p) == receipts[t]["selected_sha256"]
        d = pd.read_csv(p, sep="\t", keep_default_na=False)
        d["trait"] = t
        parts.append(d)
    selected = pd.concat(parts, ignore_index=True)
    selected.to_csv(args.run / "selected_14trait_variants.tsv.gz", sep="\t", index=False)
    counts = []
    for scope, d in (("all", selected), ("ordinary", selected.loc[~selected.oversized]),
                     ("oversized", selected.loc[selected.oversized])):
        for kind, sub in (("SNV", d.loc[d.is_snv]), ("all_REF_span", d)):
            for suffix in ("core", "10"):
                for group, g in sub.groupby("group_" + suffix):
                    counts.append(dict(scope=scope, variant_type=kind, extension=suffix, group=group,
                                       unique_variants=g.variant_key.nunique(), trait_variant_rows=len(g)))
    pd.DataFrame(counts).to_csv(args.run / "summary/selected_group_counts.tsv", sep="\t", index=False)
    dump(args.run / "projection_COMPLETE.json", dict(status="passed", traits=list(receipts),
         old_FOODIE_regression_passed=14, selected_unique_variants=selected.variant_key.nunique(),
         selected_trait_variant_rows=len(selected), no_cross_trait_pip_pooling=True,
         no_new_enrichment_or_causal_pvalues=True, receipts=receipts))


def cli():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["prepare", "project", "collect"])
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--base", type=Path, default=Path("/__vartfbridge__/work/varTFBridge"))
    p.add_argument("--panel", type=Path, default=Path("/__vartfbridge__/work/finemap_gctb_foodie_ai_20261010/panel"))
    p.add_argument("--ldsc", type=Path, default=Path("/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc"))
    p.add_argument("--sizes", type=Path, default=Path("/__vartfbridge__/shared/databases/golden_path_hg38/hg38.chrom.sizes"))
    p.add_argument("--trait", choices=ERYTHROID_TRAITS)
    a = p.parse_args()
    {"prepare": prepare, "project": project, "collect": collect}[a.stage](a)


if __name__ == "__main__":
    cli()
