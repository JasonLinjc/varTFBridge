"""Join existing S-LDSC, FINEMAP-only direct overlaps and frozen network edges."""
import csv
import gzip
import hashlib
import json
import sys
from bisect import bisect_left
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

from screen import AUDIT, B15, HIT, OUT, ROOT, U, key, manifest, rows, write

BLOOD = dict(zip(
    "baso baso_p eo eo_p hct hgb hlr hlr_p irf lym lym_p mch mchc mcv mono mono_p mpv mrv mscv neut neut_p pct pdw plt rbc rdw_cv ret ret_p wbc".split(),
    """basophil_count basophil_percentage eosinophil_count eosinophil_percentage hematocrit hemoglobin
    high_light_scatter_reticulocyte_count high_light_scatter_reticulocyte_percentage immature_reticulocyte_fraction
    lymphocyte_count lymphocyte_percentage mean_corpuscular_hemoglobin mean_corpuscular_hemoglobin_concentration
    mean_corpuscular_volume monocyte_count monocyte_percentage mean_platelet_volume mean_reticulocyte_volume
    mean_sphered_cell_volume neutrophil_count neutrophil_percentage platelet_crit platelet_distribution_width
    platelet_count red_blood_cell_count red_cell_distribution_width reticulocyte_count reticulocyte_percentage
    white_blood_cell_count""".split()))
NEW = dict(zip(
    "Basophill BP Eosinophill EP Lymphocyte LP Monocyte MP MPV Neutrophill NP Platelet_crit PDW Platelet_count WBC".split(),
    [BLOOD[k] for k in "baso baso_p eo eo_p lym lym_p mono mono_p mpv neut neut_p pct pdw plt wbc".split()]))
LIVER = set("""alanine_aminotransferase albumin apolipoprotein_a apolipoprotein_b aspartate_aminotransferase
c_reactive_protein cholesterol direct_bilirubin gamma_glutamyltransferase high_density_lipoprotein
low_density_lipoprotein shbg total_bilirubin total_protein triglycerides lipoprotein insulin_like_growth_factor_1""".split())
RENAL = set("creatinine cystatin_c urate urea phosphate calcium vitamin_d".split())
ERY = set(BLOOD.values()) - set(NEW.values())
MODELS = {"K562", "GM12878", "HepG2"}


def roles(t):
    if t in ERY:
        return {"K562":"erythroid_model"}
    if t in LIVER:
        return {"HepG2":"hepatic_model"}
    if t in ("lymphocyte_count","lymphocyte_percentage","rheumatoid_factor"):
        return {"GM12878":"B_lineage_proxy"}
    if t == "white_blood_cell_count":
        return {"GM12878":"B_lineage_partial_proxy","K562":"hematopoietic_partial_proxy"}
    if t in NEW.values():
        return {"K562":"hematopoietic_partial_proxy"}
    if t == "alkaline_phosphatase":
        return {"HepG2":"hepatic_component","U-2OS":"bone_tumour_lineage_proxy"}
    if t in RENAL:
        result = {"293":"exploratory_kidney_derived_line"}
        if t in ("urate","urea","vitamin_d"):
            result["HepG2"] = "hepatic_metabolism_component"
        return result
    if t == "glycated_haemoglobin_hba1c":
        return {"K562":"erythroid_component","HepG2":"hepatic_glucose_metabolism_component"}
    if t == "glucose":
        return {"HepG2":"hepatic_glucose_metabolism_component"}
    if t.startswith("testosterone_") or t == "oestradiol_female":
        return {"HepG2":"hepatic_steroid_handling_proxy"}
    return {}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def network_edges(hits, dest):
    net = ROOT / "foodie_bulk_network_v1_20261021/results"
    output_docs = json.loads((net / "output_manifest.json").read_text())
    inputs = json.loads((net / "input_manifest.json").read_text())
    ids = {"K562":"ENCFF976OKL","GM12878":"ENCFF978BWG","HepG2":"ENCFF775WBY"}
    candidates = defaultdict(set)
    for h in hits:
        for c in MODELS.intersection(h["footprint_cells"].split(";")):
            candidates[c,h["chrom"]].add((int(h["position"])-1,h["variant_key"]))
    expressed = defaultdict(set)
    with gzip.open(dest / "three_cell_network_edges.tsv.gz","xt") as f:
        writer = None
        for c, acc in ids.items():
            sub = f"scaffold/{c}.reference_network.tsv.gz"
            assert sha(net/sub) == output_docs[sub]["sha256"]
            source, = [p for p in inputs if p.endswith(f"/{acc}.bed.gz")]
            assert sha(Path(source)) == inputs[source]["sha256"]
            bins = {ch: sorted(v) for (cell,ch),v in candidates.items() if cell == c}
            with gzip.open(net/sub,"rt") as sf:
                for e in csv.DictReader(sf,delimiter="\t"):
                    ch=e["chrom"]
                    lo=max(int(e["fp_start"]), int(e["element_start"]))
                    hi=min(int(e["fp_end"]), int(e["element_end"]))
                    pos=bins.get(ch,[])
                    for _,v in pos[bisect_left(pos,(lo,"")):bisect_left(pos,(hi,""))]:
                        assert e["cell_context"]==c and e["assembly"]=="GRCh38"
                        ok=e["identity_status"]=="resolved" and all(
                            e[k] and float(e[k])>=1 for k in ("human_tf_tpm_rep1","human_tf_tpm_rep2",
                                                                "target_tpm_rep1","target_tpm_rep2"))
                        record=dict(variant_key=v,link_accession=acc,expressed_TF_and_target=bool(ok),**e)
                        if writer is None:
                            writer=csv.DictWriter(f,list(record),delimiter="\t",lineterminator="\n")
                            writer.writeheader()
                        writer.writerow(record)
                        if ok:
                            expressed[c,v].add((e["human_tf_symbols"],e["target_gene_symbol"]))
    return expressed


def collect(dest):
    dest.mkdir()
    prior=rows(AUDIT/"region_inventory.tsv")
    fits=dict(manifest())
    qc=[r for i in range(64) for r in rows(OUT/f"qc_{i}.tsv")]
    h=[r for i in range(64) for r in rows(OUT/f"hits_{i}.tsv.gz")]
    assert len(qc)==len(fits)==len(set(r["fit"] for r in qc))
    byfit={r["fit"]:r for r in qc}
    assert set(fits)==set(byfit)
    auditdir=ROOT/"foodie210_erythroid14_ld_audit_20261113/inventory"
    frozen={(r["variant_key"],r["locus_id"]):r for r in rows(auditdir/"candidate_trait_ld_overlay.tsv") if r["locus_id"]}
    review=[]
    validated=[]
    for r in h:
        s=byfit[r["fit"]]
        assert s["qc"]=="pass_screen"
        r["panels"]=s["panels"]
        a=frozen.get((r["variant_key"],r["locus_id"]),{}) if s["panels"]=="erythroid14_regenie" else {}
        r.update(frozen_candidate_qc=a.get("scientific_qc",""), frozen_audit_usable=a.get("audit_usable",""),
                 frozen_source=a.get("audit_source",""), prior_qc=s["prior_qc"])
        if a.get("audit_usable")=="False":
            review.append(r)
        else:
            validated.append(r)
    base=rows(B15/"region_status.tsv")
    for r in rows(B15/"footprint_hits.tsv.gz"):
        t=NEW[r["trait"]]
        validated.append(dict({k:r.get(k,"") for k in HIT},fit=str(Path(r["finemap_source"]).parent),
                              trait=t,panels="blood15_regenie",prior_qc=r["susie_state"]))
    h=validated
    assert len(h)==len({(r["fit"],r["variant_key"]) for r in h})
    write(dest/"finemap_footprint_hits.tsv.gz",h)
    write(dest/"variant_specific_holds.tsv",review,list(h[0]))
    status=[]
    path_lookup={key(r):f for f,rr in fits.items() for r in rr}
    for p in prior:
        path=path_lookup.get(key(p),"")
        s=byfit.get(path,{})
        status.append(dict(p,fit=path,screen_qc=s.get("qc","deferred"),
                           screen_reason=s.get("reason",p["action"] if not s else ""),
                           sum_pip=s.get("sum_pip",""), cap=s.get("cap","")))
    for r in base:
        s=r["finemap_screen_qc"]
        status.append(dict(panel="blood15_regenie",trait=NEW[r["trait"]],source_trait=r["trait"],
                           locus_id=r["locus_id"],prior_qc=r["susie_state"],action=r["disposition"],
                           fit=r["finemap_source"],screen_qc="pass_screen" if s=="pass_screen" else
                           ("deferred" if s=="deferred" else ("missing" if s=="no_output" else "hold")),
                           screen_reason=s,sum_pip=r["finemap_sum_pip"],cap=r["finemap_cap"]))
    assert len(status)==len(prior)+len(base)==len({key(r) for r in status})
    write(dest/"source_region_qc.tsv.gz",status)
    expressed=network_edges(h,dest)
    datasets=rows(AUDIT/"trait_reuse_summary.tsv")
    for r in rows(ROOT/"blood15_regenie_unified_ld_20261113/sources.tsv"):
        datasets.append(dict(panel="blood15_regenie",trait=NEW[r["trait"]],gwas_source=r["hpc_path"]))
    assert len(datasets)==114
    alltraits={r["trait"] for r in datasets}
    assert len(alltraits)==82
    contexts=defaultdict(dict)
    for r in rows(ROOT/"foodie82_fp10_sldsc_20261118/collection/three_annotation_results.tsv"):
        t=BLOOD.get(r["trait"],r["trait"])
        c=r["cell"]
        ann=r["annotation"]
        assert ann not in contexts[t,c]
        contexts[t,c][ann]=r
    assert {t for t,c in contexts}==alltraits and len(contexts)==1722
    bycell=defaultdict(list)
    bytrait=defaultdict(set)
    reg=defaultdict(Counter)
    for r in status:
        reg[r["trait"],r["panel"]][r["screen_qc"]]+=1
    for r in h:
        bytrait[r["trait"]].add(r["variant_key"])
        for c in r["footprint_cells"].split(";"):
            bycell[r["trait"],c].append(r)
    source=[]
    for r in datasets:
        t,p=r["trait"],r["panel"]
        stats=reg[t,p]
        source.append(dict(trait=t,panel=p,gwas=r["gwas_source"],manifest_regions=sum(stats.values()),
                           **{k:stats[k] for k in ("pass_screen","hold","missing","deferred")}))
    write(dest/"source_coverage.tsv",source)
    pairs=[]
    for (t,c),anns in sorted(contexts.items()):
        assert set(anns)=={"FPraw","FP10","NDRraw"}
        hits=bycell[t,c]
        vs={r["variant_key"] for r in hits}
        hs={r["variant_key"] for r in hits if float(r["finemap_pip"])>=.9}
        has=any(r["pass_screen"] for r in source if r["trait"]==t)
        nlinked=len({v for v in vs if (c,v) in expressed})
        row=dict(trait=t,cell=c,role=roles(t).get(c,"comparison"),screenable=has,
                 variants=len(vs) if has else "", PIP_ge_0_9_variants=len(hs) if has else "",
                 expressed_network_variants=nlinked if has and c in MODELS else "",
                 network_status="three_cell_scaffold" if c in MODELS else "not_assessed",
                 sldsc_GWAS=anns["FPraw"]["sumstats"])
        for ann,a in anns.items():
            for k,label in [("Enrichment","enrichment"),("Enrichment_std_error","SE"),("Enrichment_p","P"),
                            ("q_three_annotations_5166","q5166"),("qc_flags","qc")]:
                row[ann+"_"+label]=a[k]
        pairs.append(row)
    write(dest/"trait_cell_atlas.tsv",pairs)
    summary=[]
    for t in sorted(alltraits):
        v=bytrait[t]
        s=[r for r in source if r["trait"]==t]
        cells=roles(t)
        assert set(cells)<={c for tt,c in contexts if tt==t}
        hits={r["variant_key"] for c in cells for r in bycell[t,c]}
        hx={r["variant_key"] for c in cells for r in bycell[t,c] if float(r["finemap_pip"])>=.9}
        links={r["variant_key"] for c in cells for r in bycell[t,c] if (c,r["variant_key"]) in expressed}
        n=sum(r["pass_screen"] for r in s)
        summary.append(dict(trait=t,GWAS_panels=";".join(r["panel"] for r in s),
                            priority_cells=";".join(cells) or "no_close_model",
                            all_region_records=sum(r["manifest_regions"] for r in s),
                            passing_region_records=n,all_cell_variants=len(v) if n else "",
                            priority_cell_variants=len(hits) if n and cells else "",
                            priority_cell_PIP_ge_0_9=len(hx) if n and cells else "",
                            expressed_network_variants_in_priority_cells=len(links) if n and MODELS.intersection(cells) else ""))
    write(dest/"trait_overview.tsv",summary)
    print(json.dumps(dict(traits=len(alltraits),sources=len(source),pairs=len(pairs),
               region_records=len(status),region_status=Counter(r["screen_qc"] for r in status),
               unique_variants=len({r["variant_key"] for r in h}),fit_variant_hits=len(h),
               traits_with_hits=sum(bool(bytrait[t]) for t in alltraits),variant_holds=len(review),
               expressed_network_cell_variant_pairs=len(expressed),
               screen_qc_reasons=Counter(r.get("reason","") for r in qc if r["qc"]!="pass_screen"),
               timestamp=datetime.now().astimezone().isoformat()),indent=2))


if __name__=="__main__":
    collect(Path(sys.argv[1]))
