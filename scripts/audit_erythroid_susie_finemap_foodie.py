#!/usr/bin/env python3
"""Read a live local-finemapping snapshot without touching fit outputs.

Run on HPC; retain method-specific completion/QC and compare PIPs within trait.
No uncompleted output file is interpreted as a finished method result.
"""
import argparse
import csv
import json
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path


def read_tsv(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def key(chrom, pos, a, b):
    return (str(chrom).removeprefix("chr"), int(pos), *sorted([a.upper(), b.upper()]))


def candidate_key(row):
    a, b = row.get("ref", ""), row.get("alt", "")
    if not a or not b:
        alleles = row["variant_key"].rsplit(":", 1)[1]
        a, b = alleles.split("/" if "/" in alleles else ">", 1)
    return key(row["chrom"], row["pos"], a, b)


def write_tsv(path, rows):
    if not rows:
        return
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--gwfm", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    candidates = read_tsv(args.candidates)
    lookup = {candidate_key(row): row for row in candidates}
    assert len(lookup) == len(candidates), "Duplicate exact candidate alleles"
    by_chrom = defaultdict(list)
    for k in lookup:
        by_chrom[k[0]].append(k)
    results, trait_status, locus_status = [], [], []
    for trait_root in sorted((args.panel / "traits").iterdir()):
        trait = trait_root.name
        manifest = trait_root / "manifests/all_loci.tsv"
        if not manifest.exists():
            continue
        gwfm = {}
        for row in read_tsv(args.gwfm / f"{trait}.pip_gt_0_1.tsv"):
            k = key(row["Chrom"], row["Position"], row["A1"], row["A2"])
            if k in lookup:
                gwfm[k] = row
        count = Counter()
        count["planned"] = 0
        seen = set()
        for locrow in read_tsv(manifest):
            count["planned"] += 1
            loc = trait_root / "loci" / locrow["locus_id"]
            complete = (loc / "execution.complete").exists()
            failed = (loc / "execution.failed").exists()
            ss_done = (loc / "susie/success").exists()
            ff_done = (loc / "finemap/success").exists()
            eligible = 2 <= int(locrow["n_variants_raw"]) <= 50000
            state = ("complete" if complete else "failed" if failed else
                     "deferred" if not eligible else "pending_or_in_progress")
            count[state] += 1
            count["susie_finished"] += ss_done
            count["finemap_finished"] += ff_done
            count["both_finished"] += ss_done and ff_done
            diag = {}
            if ss_done and (loc / "susie/diagnostics.tsv").exists():
                diag = {r["metric"]: r["value"] for r in read_tsv(loc / "susie/diagnostics.tsv")}
                count["susie_nonconverged"] += diag.get("converged") != "TRUE"
                count["susie_causal_limit_flag"] += diag.get("causal_limit_review") == "TRUE"
                count["susie_boundary_flag"] += diag.get("boundary_review") == "TRUE"
            locinfo = {"trait": trait, "locus_id": locrow["locus_id"], "execution": state,
                       "susie_finished": ss_done, "finemap_finished": ff_done,
                       "variants_raw": locrow["n_variants_raw"],
                       "susie_converged": diag.get("converged", ""),
                       "susie_causal_limit": diag.get("causal_limit_review", ""),
                       "susie_boundary": diag.get("boundary_review", ""),
                       "rss_mismatch_status": diag.get("rss_mismatch_status", ""),
                       "rss_mismatch_s": diag.get("rss_mismatch_s", "")}
            locus_status.append(locinfo)
            wanted = [k for k in by_chrom[locrow["chrom"].removeprefix("chr")]
                      if int(locrow["start"]) <= k[1] <= int(locrow["end"])]
            if not wanted:
                continue
            wantset = set(wanted)
            data = {}
            if (loc / "summary.tsv").exists():
                for r in read_tsv(loc / "summary.tsv"):
                    k = key(r["chromosome"], r["position"], r["allele1"], r["allele2"])
                    if k in wantset:
                        assert k not in data, (loc, k)
                        data[k] = r
            method_pips = {}
            for method, done, file, sep, pip_col in [
                ("susie", ss_done, "susie/pip.tsv", "\t", "pip"),
                ("finemap", ff_done, "finemap/output.snp", None, "prob"),
            ]:
                method_pips[method] = {}
                if not done:
                    continue
                with (loc / file).open() as handle:
                    if sep:
                        reader = csv.DictReader(handle, delimiter=sep)
                    else:
                        header = next(handle).split()
                        reader = (dict(zip(header, line.split())) for line in handle if line.strip())
                    for r in reader:
                        k = key(r["chromosome"], r["position"], r["allele1"], r["allele2"])
                        if k in wantset:
                            pip = float(r[pip_col])
                            assert 0 <= pip <= 1, (loc, method, pip)
                            assert k not in method_pips[method]
                            method_pips[method][k] = pip
            for k in wanted:
                seen.add(k)
                c = lookup[k]
                g = gwfm.get(k, {})
                r = {"variant": c["gwfm_ids"], "variant_key": c["variant_key"],
                     **locinfo, "in_fitted_variant_set": k in data,
                     "same_trait_gwfm_pip": g.get("PIP", ""),
                     "same_trait_gwfm_rhat": g.get("GelmanRubin_R", ""),
                     "gwfm_status": "PIP_gt_0.1" if g else "not_in_PIP_gt_0.1_extract",
                     "susie_pip": method_pips["susie"].get(k, ""),
                     "finemap_pip": method_pips["finemap"].get(k, ""),
                     "foodie_id": c["foodie_id"], "top_re2g_gene": c["target_gene"],
                     "re2g_score": c["re2g_score"]}
                p, q = r["susie_pip"], r["finemap_pip"]
                if p != "" and q != "":
                    r["paired_support"] = ("both_ge_0.5" if min(p,q)>=.5 else
                                           "both_gt_0.1" if min(p,q)>.1 else
                                           "one_gt_0.1" if max(p,q)>.1 else "both_le_0.1")
                else:
                    r["paired_support"] = "incomplete_or_not_tested"
                results.append(r)
        for k in lookup.keys() - seen:
            c = lookup[k]
            g = gwfm.get(k, {})
            results.append({"variant": c["gwfm_ids"], "variant_key": c["variant_key"],
                            "trait": trait, "execution": "outside_selected_loci",
                            "same_trait_gwfm_pip": g.get("PIP", ""),
                            "same_trait_gwfm_rhat": g.get("GelmanRubin_R", ""),
                            "paired_support": "incomplete_or_not_tested"})
        trait_status.append({"trait":trait, **dict(count)})
        print(json.dumps(trait_status[-1]), flush=True)
    write_tsv(args.out / "trait_status.tsv", trait_status)
    write_tsv(args.out / "locus_status.tsv", locus_status)
    write_tsv(args.out / "foodie_candidate_method_comparison.tsv", results)
    summary = {"snapshot_utc": datetime.now(timezone.utc).isoformat(),
               "traits":len(trait_status), "candidate_variants":len(lookup),
               "loci":len(locus_status), "totals": dict(sum((Counter({k:v for k,v in r.items() if k!='trait'}) for r in trait_status), Counter())),
               "candidate_trait_support":dict(Counter(r["paired_support"] for r in results)),
               "notes":"Snapshot of successful methods only; same-trait comparison, canonical coordinate and unordered literal alleles. GWFM absent from threshold extract is unknown, not zero. Local fits use UKB25K LD, GWFM uses UKB10K LD."}
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(json.dumps(summary,indent=2))


if __name__ == "__main__":
    main()
