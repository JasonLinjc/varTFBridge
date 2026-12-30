"""Audit frozen inputs and compare eligible candidate keys on old and unified BOLT LD."""
import csv
import gzip
import hashlib
from collections import Counter, defaultdict
from pathlib import Path
import sys

from collect import model_result


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("x") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(run, evidence, clump, out, stage):
    out.mkdir()
    candidates = read(evidence / "small/all210_readable_summary.tsv")
    cases = {r["variant_key"]: r for r in read(evidence / "small/representative_cases.tsv")}
    labels = {r["trait"]: r["label"] for r in read(clump / "traits.tsv")}
    genetic = defaultdict(list)
    for r in read(evidence / "evidence/all14_genetic_tier_overlay.tsv.gz"):
        genetic[r["variant_key"],r["trait"]].append(r)
    assert len(candidates)==len({r["variant_key"] for r in candidates})==210
    c_by_label = defaultdict(list)
    for c in candidates:
        label=labels.get(c["selected_trait"])
        if label:
            c_by_label[label].append(c)

    findings = defaultdict(list)
    checks = []
    for row in read(run/"loci.tsv"):
        d=run/"loci"/row["panel"]/row["locus_id"]
        old=Path(row["original"])
        ready=(d/"prepared.success").is_file()
        immutable=(
            all(digest(d/name)==row[key] for name,key in (
                ("ld.snplist","snplist_sha256"),("summary.tsv","summary_sha256"),
                ("finemap/input.z","finemap_z_sha256")))
            if ready else None
        )
        status=dict(panel=row["panel"],locus_id=row["locus_id"],ld_ready=ready,
                    frozen_inputs_verified=immutable)
        for method in ("susie","finemap"):
            status[f"{method}_output"]=(d/method/"executed.success").is_file()
            if status[f"{method}_output"] and method=="susie":
                diag={a["metric"]:a["value"] for a in read(d/"susie/diagnostics.tsv")}
                status["susie_converged"]=diag.get("converged")
        checks.append(status)
        if row["panel"]!="blood29_bolt" or row["trait"] not in c_by_label:
            continue
        _, chrom, lo, hi = row["locus_id"].rsplit("_",3)
        valid=[]
        for c in c_by_label[row["trait"]]:
            ch,pos,alleles=c["variant_key"].split(":")
            if ch.removeprefix("chr")==chrom.removeprefix("chr") and int(lo)<=int(pos)<=int(hi):
                valid.append((c,pos,set(alleles.split(">"))))
        if not valid:
            continue
        source=read(old/"summary.tsv")
        by_pos=defaultdict(list)
        for item in source:
            by_pos[item["position"]].append(item)
        ids=[item["rsid"] for item in source]
        methods={}
        for c,pos,alleles in valid:
            result=dict(bolt_locus=row["locus_id"])
            matching=[item for item in by_pos[pos] if {item["allele1"],item["allele2"]}==alleles]
            if len(matching)!=1:
                result["bolt_status"]="no_exact_variant" if not matching else "ambiguous_variant"
            elif not immutable:
                result["bolt_status"]="ld_or_input_qc_pending"
            else:
                snp=matching[0]["rsid"]
                result.update(bolt_status="exact_variant_match",bolt_rsid=snp,
                              bolt_effect_allele=matching[0]["allele1"],bolt_z=matching[0]["z"])
                for method in ("susie","finemap"):
                    if not status[f"{method}_output"]:
                        result[f"{method}_status"]="pending"
                        continue
                    if method not in methods:
                        methods[method]=(model_result(old,method,ids,check_marker=False),
                                         model_result(d,method,ids))
                    (p,sets,m),(npip,nsets,nm)=methods[method]
                    for name,pip,cs,meta in (("old",p,sets,m),("new",npip,nsets,nm)):
                        result[f"{method}_{name}_pip"]=pip.loc[snp]
                        result[f"{method}_{name}_rank"]=int((pip>pip.loc[snp]).sum()+1)
                        result[f"{method}_{name}_cs"]=",".join(k for k,v in cs.items() if snp in v)
                        result[f"{method}_{name}_converged"]=meta["converged"]
                        result[f"{method}_{name}_cap_mass"]=meta.get("posterior_at_cap")
                    result[f"{method}_status"]="measured"
            findings[c["variant_key"]].append(result)

    overlay=[]
    for c in candidates:
        k=c["variant_key"]
        matches=genetic[k,c["selected_trait"]]
        record=dict(variant_key=k,rsid=c["rsid"],regenie_trait=c["selected_trait"],
                    frozen_regenie_pip=c["selected_finemap_pip"],
                    frozen_regenie_review=c["current_genetic_review"],
                    regenie_loci=";".join(sorted({g["locus_id"] for g in matches})),
                    role=cases.get(k,{}).get("manuscript_role",""),
                    bolt_trait=labels.get(c["selected_trait"],""),
                    review_stage=stage)
        overlay.extend({**record,**r} for r in findings.get(k,[{"bolt_status":"outside_matched_benchmark_windows"}]))
    write(out/"candidate_bolt_overlay.tsv",overlay)
    write(out/"input_verification.tsv",checks)
    write(out/"representatives.tsv",[r for r in overlay if r["role"]])
    print("Input integrity",Counter((r["ld_ready"],r["frozen_inputs_verified"]) for r in checks))
    print("Candidate coverage",Counter(r["bolt_status"] for r in overlay))
    print("Evaluated methods",Counter((m,r.get(f"{m}_status","")) for r in overlay
                                     for m in ("susie","finemap") if r["bolt_status"]=="exact_variant_match"))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:5]),sys.argv[5])
