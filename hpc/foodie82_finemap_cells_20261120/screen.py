"""Read existing fits only. Store each region once per distinct fit path."""
import csv
import gzip
import json
import math
import sys
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/__vartfbridge__/work/varTFBridge")
OUT = Path(__file__).resolve().parent
U = ROOT / "foodie82_unified_ld_20261113"
AUDIT = ROOT / "foodie82_ld_reuse_audit_20261113/inventory"
OLD = ROOT / "fine_mapping_trait_progress_20261118T134255/region_status.tsv"
B15 = ROOT / "blood15_regenie_unified_ld_20261113/finemap_first_foodie_20261120_empty_gate_v2/collection"
sys.path.insert(0, str(U / "workflow"))
from collect import Reference, interval_index
from model_reader import model_result


def rows(p):
    op = gzip.open if p.suffix == ".gz" else open
    with op(p, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, records, fields=None):
    cols = fields or list(dict.fromkeys(k for r in records for k in r))
    op = gzip.open if p.suffix == ".gz" else open
    with op(p, "xt") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def key(r):
    return r["panel"], r["trait"], r["locus_id"]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def manifest():
    prior = {key(r): r for r in rows(AUDIT / "region_inventory.tsv")}
    inventory = [r for r in rows(OLD) if r["panel"] != "blood15_regenie"]
    paths = defaultdict(list)
    for r in inventory:
        a = prior[key(r)]
        paths[r["result_locus"]].append(dict(r, prior_qc=a["prior_qc"], chrom=a["chrom"],
                                             prior_release_status=a["prior_release_status"]))
    assert "" not in paths and len(inventory) == 22911
    return list(paths.items())


HIT = "fit trait locus_id variant_key rsid chrom position ref alt effect_allele other_allele beta se n p finemap_pip finemap_map_cs ld_mac af_difference footprint_cells".split()


def screen_fit(d, record, footprints, ref, state):
    fm = d / "finemap"
    require(any((fm / s).is_file() for s in ["success", "executed.success"]), "missing_FINEMAP_marker")
    master = (fm / "master").read_text().splitlines()
    info = dict(zip(master[0].split(";"), master[1].split(";")))
    ld = Path(info["ld"]).resolve().parent
    require(Path(info["z"]).resolve() == (fm / "input.z").resolve(), "Z_master_path")
    ids = (d / "ld.snplist").read_text().splitlines()
    log = json.loads((ld / "ld.log").read_text())
    require(log["n"] == 24986 and log["method"] == "mean_imputed_centered_normalized_A1_dosage_Gram"
            and len(ids) == len(set(ids)) == log["variants"]
            and (ld / "ld.snplist").read_text().splitlines() == ids, "LD_provenance_or_order")
    pip, sets, meta = model_result(d, "finemap", ids, check_marker=False)
    cap = meta["posterior_at_cap"]
    state.update(cap=cap, sum_pip=float(pip.sum()), search_converged=meta["converged"],
                 map_k=meta["map_k"], ld_source=info["ld"])
    require(meta["converged"] and cap is not None and 0 <= cap <= 1, "search_or_cap_unknown")
    require(cap < .9 and pip.sum() < 9.5, "causal_cap_review")
    require(meta.get("cs_status") != "map_model_file_missing", "missing_MAP_CS")
    prior = record["prior_qc"]
    for token in ("rss_mismatch_diagnostic_pending_or_failed", "boundary_review", "causal_limit_review"):
        require(token not in prior, "prior_" + token)
    sm = pd.read_csv(d / "summary.tsv", sep="\t")
    fq = pd.read_csv(ld / "ld.variant_qc.tsv", sep="\t")
    z = pd.read_csv(fm / "input.z", sep=r"\s+")
    require(all(t.rsid.tolist() == ids for t in (sm, fq, z)), "regional_ID_order")
    require(all(z[col].equals(sm[col]) for col in ["allele1", "allele2", "position"])
            and np.allclose(z.beta, sm.beta, rtol=1e-6, atol=1e-10)
            and np.allclose(z.se, sm.se, rtol=1e-6, atol=1e-10), "FINEMAP_A1_or_effect")
    require(np.isfinite(sm[["beta","se","n","z","effect_allele_frequency"]]).all().all()
            and sm.se.gt(0).all() and sm.n.gt(0).all()
            and all(t.between(0, 1).all() for t in
                    (sm.effect_allele_frequency, fq.ld_a1_frequency, fq.missing_rate)), "input_numeric_QC")
    sm["af_difference"] = abs(sm.effect_allele_frequency - fq.ld_a1_frequency)
    sm["ld_mac"] = np.rint(49972 * (1 - fq.missing_rate) * np.minimum(fq.ld_a1_frequency, 1-fq.ld_a1_frequency))
    cs = set().union(*sets.values())
    selected = sm.loc[sm.rsid.isin(pip[pip >= .1].index) & sm.af_difference.le(.1) & sm.ld_mac.ge(20)]
    hits = []
    for x in selected.itertuples(index=False):
        chrom = "chr" + str(x.chromosome)
        pos = int(x.position)
        require(chrom == "chr" + record["chrom"], "chromosome_mismatch")
        a1, a2 = x.allele1, x.allele2
        if a1 not in ("A","C","G","T") or a2 not in ("A","C","G","T") or a1 == a2:
            continue
        cells = []
        for cell, (starts, ends) in footprints[chrom].items():
            i = bisect_right(starts, pos-1)-1
            if i >= 0 and pos-1 < ends[i]:
                cells.append(cell)
        if not cells:
            continue
        base = ref.base(chrom, pos-1)
        if base not in (a1, a2):
            continue
        alt = a2 if base == a1 else a1
        hits.append(dict(fit=str(d), trait=record["trait"], locus_id=record["locus_id"],
                         variant_key=f"{x.chromosome}:{pos}:{base}>{alt}", rsid=x.rsid, chrom=chrom,
                         position=pos, ref=base, alt=alt, effect_allele=a1, other_allele=a2,
                         beta=x.beta, se=x.se, n=x.n, p=x.p, finemap_pip=pip[x.rsid],
                         finemap_map_cs=x.rsid in cs, ld_mac=int(x.ld_mac), af_difference=x.af_difference,
                         footprint_cells=";".join(sorted(cells))))
    return hits


def main(part, parts):
    fits = manifest()[part::parts]
    fp = interval_index(U)
    ref = Reference(json.loads((U / "freeze.json").read_text())["fasta"])
    statuses, hits = [], []
    for path, records in fits:
        r = records[0]
        assert len({(a["trait"], a["locus_id"]) for a in records}) == 1
        state = dict(fit=path, panels=";".join(sorted(a["panel"] for a in records)), trait=r["trait"],
                     locus_id=r["locus_id"], prior_qc=r["prior_qc"], prior_release_status=r["prior_release_status"])
        try:
            found = screen_fit(Path(path), r, fp, ref, state)
            hits.extend(found)
            state.update(qc="pass_screen", hits=len(found))
        except (OSError, KeyError, ValueError, AssertionError) as exc:
            state.update(qc="hold", reason=str(exc), hits=0)
        statuses.append(state)
    write(OUT / f"qc_{part}.tsv", statuses)
    write(OUT / f"hits_{part}.tsv.gz", hits, HIT)
    print(len(statuses), len(hits))


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))
