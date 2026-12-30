#!/usr/bin/env python3
"""Read completed fits and connect eligible lipid SNVs to HepG2 edges."""
import csv
import gzip
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path("/__vartfbridge__/work/varTFBridge")
RUN = ROOT / "foodie82_unified_ld_20261113"
BENCH = ROOT / "benchmark_unified_ld_20261112"
CELL = ROOT / "foodie_three_cell_20261020"
NET = ROOT / "foodie_bulk_network_v1_20261021/results/scaffold"
sys.path.insert(0, str(RUN / "workflow"))
sys.dont_write_bytecode = True
from collect import Reference, validate
from model_reader import model_result

TRAITS = {"apolipoprotein_a", "apolipoprotein_b", "high_density_lipoprotein", "low_density_lipoprotein", "cholesterol", "triglycerides", "lipoprotein", "alanine_aminotransferase", "aspartate_aminotransferase", "gamma_glutamyltransferase", "alkaline_phosphatase", "albumin", "direct_bilirubin", "total_bilirubin", "total_protein"}
BIN = 20000


def read(p):
    op = gzip.open if p.suffix == ".gz" else open
    with op(p, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def index(rows, fn):
    bins = defaultdict(list)
    for r in rows:
        c, s, e = fn(r)
        for i in range(s // BIN, (e - 1) // BIN + 1):
            bins[c, i].append((s, e, r))
    return bins


def at(bins, c, p):
    return [r for s,e,r in bins.get((c,p//BIN), ()) if s <= p < e]


def write(p, rows, fallback):
    fields = list(dict.fromkeys(k for row in rows for k in row)) or fallback.split()
    with p.open("x") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main(out, shard, shards):
    out = Path(str(out).replace('$SLURM_ARRAY_TASK_ID', str(shard)))
    out.mkdir(exist_ok=False)
    fs = next(r for r in read(RUN/"footprints.tsv") if r["cell"]=="HepG2")
    bed = Path(fs["path"])
    assert hashlib.sha256(bed.read_bytes()).hexdigest() == fs["sha256"]
    raw = CELL/"input/HepG2_NDR_Called_Footprints.bed"
    footprints = {(r["Chrom"],int(r["Start"]),int(r["End"])) for r in read(raw)}
    with bed.open() as f:
        merged = [(c,int(s),int(e)) for c,s,e in (line.split() for line in f)]
    fp = index(merged, lambda r:r)
    scaffold = read(NET/"HepG2.reference_network.tsv.gz")
    scaffold = index(scaffold, lambda r:(r["chrom"],int(r["fp_start"]),int(r["fp_end"])))
    links = CELL/"resources_v2/input/ENCFF775WBY.bed.gz"
    assert hashlib.sha256(links.read_bytes()).hexdigest()=="3a80187073f4bacfbb1a4ecd49c4d8beed646a982b19f7ff4d9ca557e025e02a"
    re2g = index(read(links),lambda r:(r["#chr"],int(r["start"]),int(r["end"])))
    expr = {r["gene_id"]:r for r in read(NET/"HepG2.gene_expression.tsv.gz")}
    ref = Reference(json.loads((RUN/"freeze.json").read_text())["fasta"])
    manifest = read(RUN/"loci.tsv")
    counters = defaultdict(Counter)
    jobs = []
    for r in manifest:
        t=r["trait"]
        loc=RUN/"loci"/r["index"]
        checks={"started":loc.is_dir(),"ld":(loc/"prepared.success").is_file(),
                "susie":(loc/"susie/executed.success").is_file(),"finemap":(loc/"finemap/executed.success").is_file(),
                "susie_fail":(loc/"susie/execution.failed").is_file(),"finemap_fail":(loc/"finemap/execution.failed").is_file(),
                "prep_fail":(loc/"preparation.failed").is_file()}
        checks["both"]=checks["susie"] and checks["finemap"]
        for name in ("all",t):
            counters[name]["total"]+=1
            counters[name].update(k for k,v in checks.items() if v)
        if t in TRAITS and checks["both"]:
            jobs.append((r,loc,"new8304"))
    for r in read(BENCH/"loci.tsv"):
        if r["trait"] not in TRAITS or r["panel"] not in {"biochemical28_regenie","other28_regenie"}:
            continue
        jobs.append((r,BENCH/"loci"/r["panel"]/r["locus_id"],"unified_benchmark"))
    write(out/"progress.tsv",[dict(trait=t,**counters[t]) for t in ("all",*sorted(TRAITS))],"trait")
    hits, edges, status = [], [], []
    jobs = [job for j, job in enumerate(jobs) if j % shards == shard]
    for job_index, (r, loc, source) in enumerate(jobs):
        if job_index % 25 == 0:
            print(f"shard={shard} region={job_index}/{len(jobs)}", flush=True)
        chrom = "chr"+r["chrom"]
        key = {k:r[k] for k in ("panel","trait","locus_id")}
        key["source"]=source
        key["path"]=str(loc)
        key["source_input_sha256"] = r.get("summary_sha256", "")
        key["duplicate_input_panel"] = r.get("duplicate_input_panel", "")
        key["genetic_qc_scope"] = "existing_regional_screen; independent_search_and_full_LD_GWAS_consistency_not_assessed"
        try:
            ids = (loc/"ld.snplist").read_text().splitlines()
            ld = json.loads((loc/"ld.log").read_text())
            assert ld["n"]==24986 and ld["variants"]==len(ids) and ld["method"]=="mean_imputed_centered_normalized_A1_dosage_Gram"
            sp, scs, sm = model_result(loc,"susie",ids)
            fpip, fcs, fm = model_result(loc,"finemap",ids)
            cap = float(fm["posterior_at_cap"]) if fm.get("posterior_at_cap") is not None else math.nan
            fvalid = bool(fm["converged"] and math.isfinite(cap) and cap<.9 and fpip.sum()<9.5
                          and fm.get("cs_status")!="map_model_file_missing")
            svalid = bool(sm["converged"])
            status.append(dict(key,state="dual_validated",susie_converged=svalid,finemap_search_converged=fm["converged"],
                               finemap_cap=cap,finemap_sum_pip=float(fpip.sum()),finemap_screen_usable=fvalid, susie_iterations=sm.get("iterations"),
                               susie_cs_count=len(scs),finemap_map_cs_count=len(fcs)))
        except (AssertionError, OSError, KeyError, ValueError) as e:
            status.append(dict(key,state="validation_error",error=str(e)))
            continue
        # Retain each method's PIP and only use the method if its own screen passes.
        fsets = set().union(*fcs.values())
        ssets = set().union(*scs.values())
        want = {s for s,v in sp.items() if svalid and v>=.1} | {s for s,v in fpip.items() if fvalid and v>=.1}
        if not want:
            continue
        freq = {x["rsid"]:x for x in read(loc/"ld.variant_qc.tsv") if x["rsid"] in want}
        for x in read(loc/"summary.tsv"):
            snp=x["rsid"]
            if snp not in want:
                continue
            pos=int(x["position"])
            if not at(fp,chrom,pos-1):
                continue
            a1,a2=x["allele1"],x["allele2"]
            if len(a1)!=1 or len(a2)!=1 or a1==a2 or a1 not in "ACGT" or a2 not in "ACGT":
                continue
            ref_base=ref.base(chrom,pos-1)
            if ref_base not in (a1,a2):
                continue
            alt=a2 if ref_base==a1 else a1
            q=freq[snp]
            af=float(q["ld_a1_frequency"])
            d=abs(af-float(x["effect_allele_frequency"]))
            mac=round(49972*(1-float(q["missing_rate"]))*min(af,1-af))
            if d>.1 or mac<20:
                continue
            s_ok,f_ok=bool(svalid and sp[snp]>=.1),bool(fvalid and fpip[snp]>=.1)
            ld_audit = json.loads((loc/"ld.log").read_text())
            base=dict(key,variant_key=f"{chrom}_{pos}_{ref_base}_{alt}_b38",rsid=snp,chrom=chrom,pos=pos,
                      ref=ref_base,alt=alt,effect_allele=a1,other_allele=a2,beta=x["beta"],se=x["se"],p=x["p"],n=x["n"],effect_allele_frequency=x["effect_allele_frequency"],susie_pip=float(sp[snp]),
                      finemap_pip=float(fpip[snp]),susie_usable=s_ok,finemap_usable=f_ok,
                      dual_threshold=s_ok and f_ok,susie_cs=snp in ssets,finemap_map_cs=snp in fsets,
                      ld_mac=mac,af_difference=d,ld_reference_n=ld_audit["n"],ld_method=ld_audit["method"])
            gene_edges=at(re2g,chrom,pos-1)
            hits.append(dict(base,direct_re2g_edges=len(gene_edges)))
            for e in gene_edges:
                gid=e["TargetGeneEnsemblID"].split(".")[0]
                g=expr.get(gid,{})
                reg=[z for z in at(scaffold,chrom,pos-1) if z["target_gene_id"]==gid
                     and z["element_start"]==e["start"] and z["element_end"]==e["end"]
                     and (z["chrom"],int(z["fp_start"]),int(z["fp_end"])) in footprints]
                tf=sorted({z["human_tf_symbols"] for z in reg if z["identity_status"]=="resolved" and z["human_tf_symbols"]
                           and all(v and float(v)>=1 for v in (z["human_tf_tpm_rep1"],z["human_tf_tpm_rep2"]))})
                edge=dict(base,gene=e["TargetGene"],gene_id=gid,cre=e["name"],tss=e["TargetGeneTSS"],
                          re2g_score=e["Score"],re2g_accession="ENCFF775WBY",tpm_rep1=g.get("rep1",""),
                          tpm_rep2=g.get("rep2",""),expressed_both=all(g.get(k) and float(g[k])>=1 for k in ("rep1","rep2")),
                          expressed_TF_motif_components=";".join(tf),
                          footprint_ids=";".join(sorted({z["footprint_id"] for z in reg})))
                edges.append(edge)
    write(out/"fit_qc.tsv",status,"trait state")
    write(out/"footprint_hits.tsv",hits,"trait variant_key")
    write(out/"direct_hepg2_links.tsv",edges,"trait variant_key gene")
    print(json.dumps({"progress":{k:dict(v) for k,v in counters.items() if k in TRAITS|{"all"}},
                      "fit_qc":{str(k):v for k,v in Counter((x["source"],x["state"]) for x in status).items()},
                      "footprint_hits":len(hits),"direct_edges":len(edges),"expressed_edges":sum(r["expressed_both"] for r in edges),
                      "expressed_edges_with_TF":sum(bool(r["expressed_both"] and r["expressed_TF_motif_components"]) for r in edges)},indent=2))

if __name__=="__main__":
    main(Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))
