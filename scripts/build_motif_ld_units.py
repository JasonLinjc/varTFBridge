#!/usr/bin/env python3
"""Aggregate-only LD assessment of selected variants; no participant export."""
import argparse
import json
from pathlib import Path
import hashlib

import numpy as np
import pandas as pd

LD_PATTERN = "/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr{chrom}_GEL"


class UnionFind:
    def __init__(self, keys):
        self.parent = {k: k for k in keys}

    def find(self, x):
        if self.parent[x] != x:
            self.parent[x] = self.find(self.parent[x])
        return self.parent[x]

    def union(self, x, y):
        self.parent[self.find(y)] = self.find(x)


def decode(block, n):
    packed = np.frombuffer(block, dtype=np.uint8)
    codes = ((packed[:, None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3).ravel()[:n]
    return np.array([2., np.nan, 1., 0.], dtype=np.float32)[codes]


def merge_spans(frame, graph):
    """A long-range edge must also absorb intervening overlapping loci."""
    while True:
        units = []
        for key, sub in frame.assign(unit=frame.locus_id.map(graph.find)).groupby("unit"):
            units.append((int(sub.start.min()), int(sub.end.max()), key))
        changed = False
        previous = None
        for start, end, key in sorted(units):
            if previous is not None and start <= previous[1]:
                graph.union(previous[2], key)
                previous = (previous[0], max(end, previous[1]), previous[2])
                changed = True
            else:
                previous = (start, end, key)
        if not changed:
            return


def main(args):
    args.out.mkdir(parents=True, exist_ok=False)
    targets = pd.read_csv(args.targets, sep="\t", dtype={"hg38_chrom": str})
    variants = targets.drop_duplicates("variant_key").sort_values("variant_key")
    assert variants.rsid.is_unique, "SNP ID ambiguities require explicit resolution"
    manifest = pd.read_csv(args.manifest, sep="\t", dtype={"chrom": str})
    manifest = manifest.loc[manifest.locus_id.isin(variants.locus_id)]
    assert set(variants.locus_id) == set(manifest.locus_id)
    # Manifest bounds are hg38 1-based inclusive.
    manifest["start"] = manifest.start.astype(int) - 1
    manifest["end"] = manifest.end.astype(int)
    qc, memberships, cross_edges, reference = [], [], [], []
    for chrom, sub in variants.groupby("hg38_chrom", sort=False):
        chrom = str(chrom).removeprefix("chr")
        sub = sub.reset_index(drop=True)
        prefix = LD_PATTERN.format(chrom=chrom)
        n = 0
        with open(prefix + ".fam") as handle:
            for line in handle:
                fields = line.split()
                assert fields[2:4] == ["0", "0"], "Nonfounder reference"
                n += 1
        assert n == 24986, n
        width = (n + 3) // 4
        wanted = {r.rsid: (i, r) for i, r in enumerate(sub.itertuples())}
        selected = []
        with open(prefix + ".bim") as handle:
            for row_index, line in enumerate(handle):
                fields = line.split()
                if fields[1] not in wanted:
                    continue
                i, r = wanted[fields[1]]
                assert int(fields[3]) == int(r.hg38_pos), (r.variant_key, "position")
                assert set(fields[4:6]) == {r.ref, r.alt}, (r.variant_key, "alleles")
                assert fields[0].removeprefix("chr") == chrom
                selected.append((row_index, i, fields[4]))
        assert len(selected) == len(sub) and len({s[1] for s in selected}) == len(sub), "Missing/duplicate BIM SNP"
        matrix = np.empty((len(sub), n), dtype=np.float32)
        with open(prefix + ".bed", "rb") as handle:
            assert handle.read(3) == b"\x6c\x1b\x01"
            for row_index, i, a1 in selected:
                handle.seek(3 + row_index * width)
                block = handle.read(width)
                assert len(block) == width
                x = decode(block, n)
                missing = np.isnan(x)
                assert missing.mean() <= .02 and not missing.all()
                mean = float(np.nanmean(x))
                freq = mean / 2
                mac = 2 * (n - int(missing.sum())) * min(freq, 1 - freq)
                assert mac >= 19.999, (sub.iloc[i].variant_key, mac)
                x -= mean
                x[missing] = 0
                norm = np.linalg.norm(x)
                assert norm > 0
                matrix[i] = x / norm
                qc.append(dict(variant_key=sub.iloc[i].variant_key, rsid=sub.iloc[i].rsid,
                               chrom=chrom, reference_a1=a1, a1_frequency=freq,
                               missing_rate=float(missing.mean()), minor_allele_count=mac))
        correlation = matrix @ matrix.T
        del matrix
        assert np.isfinite(correlation).all()
        assert np.max(np.abs(np.diag(correlation) - 1)) < 1e-4
        assert np.max(np.abs(correlation)) < 1.0001
        correlation = np.clip(correlation, -1, 1)
        np.fill_diagonal(correlation, 1)
        r2 = correlation.astype(float) ** 2
        np.savez_compressed(args.out / f"chr{chrom}.aggregate_ld.npz",
                            variant_key=sub.variant_key.to_numpy(dtype=str), r=correlation)
        locus = sub.locus_id.to_numpy()
        loc = manifest.loc[manifest.chrom.eq(chrom)].copy()
        assert set(loc.locus_id) == set(locus)
        primary = None
        for threshold in (.1, .2):
            graph = UnionFind(loc.locus_id)
            left, right = np.where(np.triu(r2 >= threshold, k=1) & (locus[:, None] != locus[None, :]))
            for i, j in zip(left, right):
                graph.union(locus[i], locus[j])
                if threshold == .1:
                    cross_edges.append(dict(chrom=chrom, left_variant=sub.iloc[i].variant_key,
                                            right_variant=sub.iloc[j].variant_key,
                                            left_locus=locus[i], right_locus=locus[j], r2=float(r2[i, j])))
            merge_spans(loc, graph)
            if threshold == .1:
                primary = graph
            unit_ids = np.array([graph.find(k) for k in locus])
            cross = unit_ids[:, None] != unit_ids[None, :]
            max_residual = float(r2[cross].max()) if cross.any() else 0.
            for unit, frame in loc.assign(unit=loc.locus_id.map(graph.find)).groupby("unit"):
                unit_id = f"{args.trait}_chr{chrom}_{int(frame.start.min())}_{int(frame.end.max())}_r2{threshold}"
                for row in frame.itertuples():
                    memberships.append(dict(trait=args.trait, threshold=threshold, chrom=chrom,
                                            locus_id=row.locus_id, unit_id=unit_id,
                                            unit_start=int(frame.start.min()), unit_end=int(frame.end.max()),
                                            original_start=int(row.start), original_end=int(row.end),
                                            max_cross_unit_r2=max_residual))
        reference.append(dict(chrom=chrom, variants=len(sub), n=n,
                              file_metadata={str(Path(prefix + suffix)): {
                                  "bytes": Path(prefix + suffix).stat().st_size,
                                  "mtime_ns": Path(prefix + suffix).stat().st_mtime_ns}
                                  for suffix in (".bed", ".bim", ".fam")}))
        print(f"{args.trait} chr{chrom}: {len(sub)} target variants checked", flush=True)
    pd.DataFrame(qc).to_csv(args.out / "variant_ld_qc.tsv", sep="\t", index=False)
    pd.DataFrame(memberships).to_csv(args.out / "unit_membership.tsv", sep="\t", index=False)
    pd.DataFrame(cross_edges, columns=["chrom", "left_variant", "right_variant", "left_locus",
                                     "right_locus", "r2"]).to_csv(args.out / "cross_locus_ld.tsv", sep="\t", index=False)
    report = dict(trait=args.trait, status="ld_units_verified", variants=len(variants),
                  method_target_rows=len(targets), loci=len(manifest),
                  units={str(t): len({r["unit_id"] for r in memberships if r["threshold"] == t})
                         for t in (.1, .2)}, cross_locus_edges_ge01=len(cross_edges),
                  references=reference, code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  genotype_exported=False,
                  gctb_caveat="UKB25K LD sensitivity; GCTB PIPs were produced with UKB10K.")
    (args.out / "summary.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("targets", "manifest", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--trait", required=True)
    main(p.parse_args())
