"""Add trait-matched SuSiE and GCTB evidence to the frozen regional FOODIE screen."""
import csv
import gzip
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

out = Path(__file__).resolve().parent
root = out.parent
atlas = root / "foodie82_finemap_cells_20261120/collection"
gw = root / "blood15_regenie_gwfm_hg38_20261120"
mot = root / "foodie_fimo_sensitivity_20261120/collection"


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def save(path, data):
    with path.open("x") as f:
        w = csv.DictWriter(f, list(data[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def targets():
    return [r for r in read(atlas / "finemap_footprint_hits.tsv.gz") if r["panels"] == "blood15_regenie"]


def extract(code):
    import subprocess
    import tempfile
    p = gw / "traits" / code
    target = [r for r in targets() if trait_code(r) == code]
    ids = {r["rsid"] for r in target}
    # Match coordinates/alleles subsequently; position lookup retains alternative rsID aliases.
    positions = {r["position"] for r in target}
    prefix = p / "results" / (code + "_hg38")
    assert (p / "status/export.complete").is_file() and (p / "qc/postfit.json").is_file()
    with tempfile.TemporaryDirectory() as folder:
        keys = Path(folder)/"positions"
        keys.write_text("\n".join(positions)+"\n")
        with (out / (code+".extract.tsv")).open("x") as dest:
            with subprocess.Popen(["gzip","-dc",str(prefix)+".forward.snpRes.gz"],stdout=subprocess.PIPE) as decomp:
                subprocess.run(["awk","-F","\t","NR==FNR{p[$1]=1;next} FNR==1 || $4 in p",str(keys),"-"],stdin=decomp.stdout,stdout=dest,check=True)
                decomp.stdout.close()
                if decomp.wait(): raise RuntimeError("Decompression failed")
        ids.update(r["Name"] for r in read(out/(code+".extract.tsv")))
        keys.write_text("\n".join(ids)+"\n")
        with (out/(code+".observed")).open("x") as dest:
            subprocess.run(["awk","NR==FNR {ids[$1]=1; next} $1 in ids {print $1}",str(keys),str(p/"input_ma"/(code+".gwas.ma"))],stdout=dest,check=True)


def trait_code(row):
    return Path(row["fit"]).parent.parent.name


def collect():
    traits = [r["trait"] for r in read(gw / "workflow/traits.tsv")]
    lookup = {}
    for code in traits:
        p = gw/"traits"/code; prefix = p/"results"/(code+"_hg38")
        if not (out/(code+".extract.tsv")).is_file(): continue
        bykey=defaultdict(list)
        for x in read(out/(code+".extract.tsv")):
            bykey[x["Chrom"],x["Position"],frozenset((x["A1"],x["A2"]))].append(x)
        with Path(str(prefix)+".skepticalSNPs").open() as f:
            skeptical={line.split()[1] for line in f if line.strip()}
        cs=defaultdict(list)
        with Path(str(prefix)+".lcs").open() as f:
            next(f)
            for line in f:
                v=line.split()
                for rs in v[7].split(","):cs[rs].append((v[0],v[1],v[6]))
        lookup[code]=(bykey,set((out/(code+".observed")).read_text().splitlines()),skeptical,cs,json.loads((p/"qc/postfit.json").read_text()))
    priority=defaultdict(list)
    for r in read(atlas/"priority_cell_hits.tsv.gz"):
        if r["source_panels"]=="blood15_regenie":priority[r["fit"],r["variant_key"]].append(r)
    motifs={r["id"]:r for r in read(mot/"variant_thresholds.tsv")}
    byfit=defaultdict(list)
    for r in targets():byfit[r["fit"]].append(r)
    result=[]; functional=[]
    for fit, rr in byfit.items():
        s=Path(fit)/"susie"
        diag={r["metric"]:r["value"] for r in read(s/"diagnostics.tsv")} if (s/"diagnostics.tsv").is_file() else {}
        bys=defaultdict(list);scs=defaultdict(list)
        for x in read(s/"pip.tsv") if (s/"pip.tsv").is_file() else ():
            bys[x["chromosome"].removeprefix("chr"),x["position"],frozenset((x["allele1"],x["allele2"]))].append(x)
        for x in read(s/"credible_sets.tsv") if (s/"credible_sets.tsv").is_file() else ():
            scs[x["rsid"]].append(x["credible_set"])
        for r in rr:
            k=r["variant_key"];code=trait_code(r)
            key=(r["chrom"].removeprefix("chr"),r["position"],frozenset((r["ref"],r["alt"])))
            sx=bys.get(key,[]); sr=sx[0] if len(sx)==1 else {}
            valid_s=bool(sr) and diag.get("converged")=="TRUE" and (s/"success").exists()
            sflags=";".join(m for m in ("causal_limit_review","boundary_review") if diag.get(m)=="TRUE")
            cs=[];x={};gstate="pending_export"; gsource="";gflags="";gsd="";rflag="";sk="";gp=None;effect=""
            if code in lookup:
                pool,obs,skept,mem,post=lookup[code]
                hits=pool.get(key,[])
                gstate="matched" if len(hits)==1 else "absent_from_forward_export" if not hits else "ambiguous"
                gflags=";".join(post["parameters_requiring_review"]);gsd=";".join(post.get("nonfinite_parameter_sd",[]))
                if len(hits)==1:
                    x=hits[0];name=x["Name"];gp=float(x["PIP"]);cs=mem.get(name,[])
                    gsource="input_ma_record" if name in obs else "imputed_only"
                    rh=float(x["GelmanRubin_R"]);rflag=not math.isfinite(rh) or rh>1.2
                    sk=name in skept
                    effect=float(x["A1Effect"])*(1 if x["A1"]==r["effect_allele"] else -1)
            fp=float(r["finemap_pip"]); sp=float(sr["pip"]) if valid_s else None
            both=fp>=.5 and sp is not None and sp>=.5
            three=both and gp is not None and gp>=.5
            pr=priority.get((fit,k),[]); pid=k.replace(":","_").replace(">","_");v=motifs.get(pid,{})
            row=dict(**r,source_code=code,susie_pip_reported=sr.get("pip",""),susie_use=valid_s,
                susie_converged=diag.get("converged",""),susie_cs=";".join(scs.get(sr.get("rsid"),[])),
                susie_region_flags=sflags,susie_rss=diag.get("rss_mismatch_status",""),
                gctb_status=gstate,gctb_rsid=x.get("Name",""),gctb_pip=x.get("PIP",""),
                gctb_rhat=x.get("GelmanRubin_R",""),gctb_rhat_flag=rflag,gctb_skeptical=sk,
                gctb_cs_id_size_unconverged=";".join("/".join(y) for y in cs),
                gctb_source=gsource,gctb_global_flags=gflags,gctb_nonfinite_parameter_sd=gsd,
                gctb_effect_on_regional_effect_allele=effect,regional_both_ge05=both,three_ge05=three,
                priority_cells=";".join(x["cell"] for x in pr))
            result.append(row)
            for cell in pr:
                c=cell["cell"]
                m={f"FIMO_{t}":";".join(e.split("/",1)[1] for e in v.get("TF_"+t,"").split(";") if e.startswith(c+"/")) for t in ("1e-05","0.0001","0.001")}
                functional.append(dict(**row,cell=c,cell_role=cell["cell_role"],network_pairs=cell["cell_TF_gene_pairs"],**m))
    assert len({(r["fit"],r["variant_key"]) for r in result})==len(result)
    save(out/"candidate_overlay.tsv",result);save(out/"priority_cell_overlay.tsv",functional)


if __name__=="__main__":
    if sys.argv[1]=="collect": collect()
    else: extract(sys.argv[1])
