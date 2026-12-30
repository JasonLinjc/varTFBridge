"""Render the bounded three-candidate manuscript review from verified project outputs."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

REPORTS = Path(__file__).resolve().parents[1] / "reports"
OUT = REPORTS / "manuscript_locus_review_20261104"
BATCH = REPORTS / "luciferase_first_batch_preorder_20261022"
LEARN = REPORTS / "luciferase_learning_20261102"
MASTER = REPORTS / "manuscript_evidence_audit_20261102"
BIND = REPORTS / "four_locus_binding_targets_20261021"
FOCUS = "rs144204502"


def j(path):
    return json.loads(path.read_text())


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, data):
    with (OUT/name).open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def transcript_review(annotation, variant):
    tx = []
    pos = variant["snp_pos1"]
    for x in annotation["annotation_transcripts"]:
        if x["gene_name"] not in {"TK1", "AFMID"}:
            continue
        ident = x["transcript_id"]
        tss = x["tss0"] + 1
        signed = (pos-tss)*(1 if x["strand"]=="+" else -1)
        feats = sorted({f["feature"] for f in variant["features_at_snp"] if f["transcript_id"]==ident})
        starts = [f for f in variant["features_in_fragment"]
                  if f["transcript_id"]==ident and f["feature"]=="start_codon"]
        before_start = any((pos-1 < f["start0"] if x["strand"]=="+" else pos-1 >= f["end0"])
                           for f in starts)
        relation = "5prime_UTR" if "UTR" in feats and before_start else (
            "upstream_of_TSS" if signed<0 else "within_transcript_span" if x["start0"]<=pos-1<x["end0"] else "downstream_of_transcript")
        expr=x.get("k562_rna",{})
        tx.append(dict(gene=x["gene_name"],transcript=ident,strand=x["strand"],tss_hg38_1based=tss,
                       snp_distance_transcription_direction_bp=signed,is_MANE_Select="MANE_Select" in x["tags"],
                       annotation_at_snp=",".join(feats),variant_relation=relation,
                       in_plotted_CRE=variant["start0"]<=x["tss0"]<variant["end0"],
                       RNA_rep1_TPM=expr.get("rep1",{}).get("tpm","") if expr else "",
                       RNA_rep2_TPM=expr.get("rep2",{}).get("tpm","") if expr else "",
                       RNA_ID_mapping=x.get("rna_id_mapping","")))
    write("rs144204502_transcripts.tsv", tx)
    return tx


def ledger(chains, motifs):
    stability = {r["rsid"]:r for r in j(MASTER/"stability_comparison.json")}
    mac = j(REPORTS/"rs144204502_mac_sensitivity_20261103/final_collection_summary.json")
    assert mac["completed"]==12 and all(b["target_pip_min"]==b["target_pip_max"]==1 for b in mac["branches"])
    chip = {r["rsid"]:r for r in rows(MASTER/"six_case_candidate_summary.tsv")}
    coloc = rows(BIND/"candidate_gene_coloc_rows.tsv")
    crispr = rows(BIND/"whole_CRE_CRISPR_audit.tsv")
    literature = rows(MASTER/"literature_edge_ledger.tsv")
    output=[]
    for r in rows(LEARN/"candidate_evidence.tsv"):
        rs=r["rsid"]
        st=stability[rs]
        cc=[c for c in chains if c["rsid"]==rs and c["primary_ordinary_priority"].startswith("P1")]
        gs=sorted({(c["target_gene_symbol"],float(c["re2g_score"])) for c in cc})
        pp={(c["tf_component"],c["target_gene_symbol"]):c for c in cc}
        measured=[float(c["q_K562_candidate_pairs"]) for c in pp.values() if c["q_K562_candidate_pairs"]]
        assert all(v>.05 for v in measured)
        hs=[]
        for g,_ in gs:
            data=[float(c["H4_conservative"]) for c in coloc if c["gene"]==g and c["trait"]==r["trait"] and c["variant_key"]==r["variant_key"] and c["tissue"] in ["Whole_Blood","Spleen"] and c["status"]=="tested"]
            hs.append(f"{g}={max(data):.5g}" if data else f"{g}=未覆盖")
        cr=[c for c in crispr if c["rsid"]==rs]
        observed="; ".join(f"{g} {score:.5f}" for g,score in gs)
        output.append(dict(rsid=rs,hg38=r["variant_key"],trait=r["trait"],effect_allele=r["alt"],GWAS_beta=r["gwas_beta_alt"],
          original_FINEMAP_PIP=r["finemap_pip"],original_GCTB_PIP=r["gctb_PIP"],original_GCTB_warning=st.get("gctb_global_warning",r["gctb_global_warning"]),
          source_FINEMAP_QC=r["finemap_qc_screen"],source_GCTB_QC=r["gctb_qc_screen"],source_kmax10_screen=r["kmax10_saturation_screen"],
          original_input_repeat_PIP=f"{st['target_pip_min']:.6g}–{st['target_pip_max']:.6g}",
          original_input_repeat_QC="k10/k20有饱和及区域不稳定" if rs==FOCUS else "MRV全局NumSnp2 Rhat=1.5312" if rs=="rs10133795" else "代表性状的重复搜索稳定",
          MAC20_MAC50_PIP="1.000 / 1.000" if rs==FOCUS else "未测",
          target_CS="12次均单变异 (模型k=5/6/7)" if rs==FOCUS else "单变异 (k=2/3)" if rs=="rs4332427" else "k=1含4个、k=2含3个",
          FOODIE_fp=r["raw_FP_ids"],FP_hg38_BED=f"{cc[0]['fp_start']}-{cc[0]['fp_end']}",
          CRE_hg38_BED=cc[0]["element_id"],TF_hypothesis=r["TF_hypotheses"],selected_ChIP_matching_TFs=chip[rs]["scope_verified_selected_ChIP_matching_TFs"],
          motif_origins="; ".join(f"{x['TF']}:{x['origin']}" for x in motifs if x["rsid"]==rs),
          predicted_ALT_activity=r["ai_direction"],robust_AI_assays=f"{r['AI_robust_assays']}/{r['AI_total_assays']}",
          P1_DNase_only_rE2G=observed,K562_P1_TF_target_BH_measured=len(measured),
          K562_P1_TF_target_BH_significant=sum(q<=.05 for q in measured),K562_P1_min_BH_q=min(measured) if measured else "",
          trait_blood_spleen_max_conservative_H4="; ".join(hs),
          overlapping_CRE_CRISPR_tests=sum(int(c["overlapping_CRE_tests"]) for c in cr) if cr else "本次CRE审查未覆盖",
          transcript_alternative="TK1-203 5′ UTR" if rs==FOCUS else "当前审查无UTR重叠",
          literature="现有文献账本未核实同SNP完整机制" if any(x["rsid"]==rs for x in literature) else "未核对"))
    write("three_candidate_evidence.tsv",output)


def figure(variant, tx, motifs, chain):
    plt.rcParams.update({"font.size":10,"svg.fonttype":"none","pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
    pos=variant["snp_pos1"]
    fp0,fp1=int(chain["fp_start"]),int(chain["fp_end"])
    assert fp0<=pos-1<fp1 and variant["reference_sequence"][pos-1-variant["start0"]]=="C"
    alleles="#9c2949"; teal="#227d78"; blue="#386897"; gray="#66737e"
    fig=plt.figure(figsize=(11.4,7.1))
    grid=fig.add_gridspec(2,2,height_ratios=[1.15,1],width_ratios=[1.1,1],left=.14,right=.97,top=.85,bottom=.13,hspace=.67,wspace=.46)
    a=fig.add_subplot(grid[0,:]); b=fig.add_subplot(grid[1,0]); c=fig.add_subplot(grid[1,1])
    fig.suptitle("rs144204502 at the TK1 / AFMID promoter",x=.055,y=.97,ha="left",fontsize=20,weight="bold")
    fig.text(.055,.91,"K562   /   GRCh38 chr17   /   MCV fine-mapping   /   genomic allele C → T",color=gray)
    a.set_title("A    Transcription initiation across the 652 bp DNase-only rE2G element",loc="left",weight="bold",fontsize=12)
    lo,hi=variant["start0"]+1,variant["end0"]
    a.set_xlim(lo-8,hi+8);a.set_ylim(-.5,2.65);a.set_yticks([0,1,2],["CAGE peaks","AFMID  →","←  TK1"])
    a.axvspan(fp0+.5,fp1+.5,color="#d8ede6")
    for gene,y in [("TK1",2),("AFMID",1)]:
        group=[r for r in tx if r["gene"]==gene and r["in_plotted_CRE"]]
        for t in {r["tss_hg38_1based"] for r in group}:
            a.vlines(t,y-.16,y+.16,color=gray,linewidth=1.2)
        mane=next(x["tss_hg38_1based"] for x in group if x["is_MANE_Select"])
        a.scatter(mane,y,marker="v",s=58,color=blue,zorder=4)
        a.text(mane,y+.26,f"MANE {mane:,}",ha="center",fontsize=9,color=blue)
    utr=next(f for f in variant["features_at_snp"] if f["feature"]=="UTR" and f["transcript_name"]=="TK1-203")
    a.hlines(1.76,utr["start0"]+.5,utr["end0"]+.5,colors=teal,lw=2.5)
    a.text(utr["end0"]+8,1.76,"TK1-203 5′ UTR",fontsize=9,ha="left",va="center",color=teal)
    cage=j(BATCH/"cage_review.json")["peaks"]
    for p in cage:
        if p["chrom"]=="chr17" and p["start0"]<hi and p["end0"]>lo and p["active_ge1tpm_in_2reps"]:
            a.hlines(0,p["start0"]+.5,p["end0"]+.5,color=teal,lw=8)
    a.axvline(pos,color=alleles,ls="--",lw=1.3)
    a.text(pos-.5,-.26,"SNP",ha="right",fontsize=9,color=alleles)
    a.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f"{int(x):,}"))
    a.set_xlabel("hg38 genomic position (1-based)")
    b.set_title("B    Sequence motifs in the FOODIE footprint",loc="left",weight="bold",fontsize=11)
    b.axvspan(fp0+.5,fp1+.5,color="#d8ede6")
    selected=sorted([m for m in motifs if m["rsid"]==FOCUS],key=lambda x:["E2F8","E2F6","TFDP1","NFIX","ZIC2"].index(x["TF"]))
    for i,m in enumerate(selected):
        l,h=int(m["start0"]),int(m["end0"])
        assert fp0<=l<=pos-1<h<=fp1
        score=float(m["alt_score"])-float(m["ref_score"])
        b.hlines(i,l+.5,h+.5,color=teal if score<0 else "#c37626",lw=6)
        b.text(h+.85,i,f"{score:+.1f}",va="center",fontsize=9)
    b.axvline(pos,color=alleles,ls="--");b.set_yticks(range(5),[x["TF"]+" ("+x["strand"]+")" for x in selected]);b.invert_yaxis()
    b.set_xlim(fp0-2,fp1+3);b.set_xticks([fp0+1,pos,fp1],["−8","0"," +7"])
    b.set_xlabel("Base relative to SNP   ·   labels show Δ motif score")
    c.set_title("C    Predicted ALT direction by K562 assay",loc="left",weight="bold",fontsize=11)
    ai=[x for x in rows(LEARN/"candidate_AI_assays.tsv") if x["rsid"]==FOCUS]
    for i,x in enumerate(ai):
        for k,key in enumerate(["effect","reverse_effect"]):
            v=float(x[key]); c.text(k,i,"Loss" if v<0 else "Gain",ha="center",va="center",color=teal if v<0 else "#b16820",weight="bold")
    c.set_yticks(range(6),[x["model"].capitalize()+" · "+x["assay"] for x in ai],fontsize=9);c.set_ylim(5.6,-.6)
    c.set_xticks([0,1],["Forward","Reverse"]);c.set_xlim(-.45,1.45);c.tick_params(length=0)
    for ax in [a,b,c]:
        ax.spines["left"].set_visible(False);ax.tick_params(axis="y",length=0)
    fig.text(.055,.038,"A  Gray ticks mark distinct annotated TSSs inside the element. Teal CAGE peaks are active in ≥2 replicates.   B  Shading marks the 16 bp footprint.",fontsize=9,color=gray)
    for ext in ["png","pdf","svg"]:
        fig.savefig(OUT/("rs144204502_locus."+ext),dpi=180)
    plt.close(fig)


def main():
    annotation=j(BATCH/"fragment_verification.json")
    variant=next(x for x in annotation["variants"] if x["rsid"]==FOCUS)
    tx=transcript_review(annotation,variant)
    motifs=rows(LEARN/"motif_geometry.tsv")
    chains=rows(OUT/"chain_pair_extract.tsv")
    ledger(chains,motifs)
    figure(variant,tx,motifs,next(c for c in chains if c["rsid"]==FOCUS))


if __name__=="__main__":
    main()
