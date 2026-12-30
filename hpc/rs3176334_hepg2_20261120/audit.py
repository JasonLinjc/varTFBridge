"""Extract the frozen ALT/AST evidence and rescore SNP-spanning motif alignments."""
import csv
import gzip
import json
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np

D = Path(__file__).resolve().parent
ROOT = D.parent
OLD = ROOT / "hepg2_lipid_liver_screen_20261118"
OT = ROOT / "foodie984_opentargets_20261120"
sys.path.insert(0, str(ROOT / "rs13066793_rs548069293_liver_followup_20261113"))
from helpers import chr_sequence
from run_motif_perturbation_pilot import load_pwms

def read(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as f:
        yield from csv.DictReader(f, delimiter="\t")

def save(name, rows):
    with (D / name).open("x") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

rs = "rs3176334"
key = "6_36680587_T_C"
traits = {"alanine_aminotransferase", "aspartate_aminotransferase"}
chains = [r for r in read(OLD / "candidate_chains.tsv") if r["rsid"] == rs and r["trait"] in traits]
assert len(chains) == 8
save("original_evidence.tsv", chains)
mot = OLD / "motif"
left, right, snp = 36680579, 36680603, 36680586
seq = chr_sequence("chr6", left - 10, right + 10)
i = snp - left + 10
assert seq[i] == "T"
records = (mot / "alleles.fa").read_text().splitlines()
fasta = dict(zip((x[1:] for x in records[::2]), records[1::2]))
sites = [k[:-4] for k,v in fasta.items() if k.endswith("_REF") and v == seq and fasta[k[:-4]+"_ALT"] == seq[:i]+"C"+seq[i+1:]]
assert len(sites) == 1
site = sites[0]
fimo = {}
for row in read(mot / "fimo.tsv"):
    if row["sequence_name"] in {site+"_REF",site+"_ALT"}:
        fimo[row["motif_id"],int(row["start"])-1,int(row["stop"]),row["strand"],row["sequence_name"][-3:]] = float(row["p-value"])
db = ROOT.parents[1] / "TFBS_calling_benchmarking/JASPAR2026"
pfm = db / "JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt"
names = dict(line[1:].split(maxsplit=1) for line in pfm.read_text().splitlines() if line.startswith(">"))
codes = np.array(["ACGT".index(b) for b in seq])
kept = []
for profile, pwm in load_pwms(pfm, names).items():
    w = len(pwm)
    for a in range(max(0,i-w+1), min(i,len(seq)-w)+1):
        b = a+w
        for strand,m in (("+",pwm),("-",pwm[::-1,::-1])):
            bits = m[np.arange(w),codes[a:b]].sum()
            delta = m[i-a,1]-m[i-a,3]
            modulation = delta/np.ptp(m,axis=1).max()
            if abs(modulation)<.1 or max(bits,bits+delta)<.5*m.max(axis=1).sum():
                continue
            ref,alt = [fimo.get((profile,a,b,strand,allele)) for allele in ("REF","ALT")]
            kept.append(dict(profile=profile,TF=names[profile],start0=left-10+a,end0=left-10+b,strand=strand,
                        raw_contained=a>=10 and b<=len(seq)-10,REF_p=ref,ALT_p=alt,delta_bits=delta,
                        modulation=modulation,strict=min(ref or 1,alt or 1)<=1e-5))
kept.sort(key=lambda r:(not r["raw_contained"],min(r["REF_p"] or 1,r["ALT_p"] or 1)))
assert len(kept)==25 and sum(r["raw_contained"] for r in kept)==21 and sum(r["strict"] for r in kept)==1
save("motif_alignments.tsv",kept)
genes = []
sl = [r for r in read(OT/"collection/matched_GWAS_memberships.tsv.gz") if r["id"]==key and r["trait"] in traits]
assert len(sl)==12
save("external_signals.tsv",sl)
for r in sl:
    sig=json.loads((OT/"signals"/(r["signal"]+".json")).read_text())
    l2={x["target"]["approvedSymbol"]:x["score"] for x in sig["l2GPredictions"]["rows"]}
    liver={}
    for q in sig["colocalisation"]["rows"]:
        st=q["otherStudyLocus"]["study"]
        if st["studyType"]=="eqtl" and "liver" in ((st["biosample"] or {}).get("biosampleName") or "").lower() and st["target"] and q["h4"] is not None:
            g=st["target"]["approvedSymbol"];liver[g]=max(liver.get(g,0),q["h4"])
    for g in sorted(set(l2)|set(liver)|{"CDKN1A","PANDAR","RAB44"}):
        genes.append(dict(trait=r["trait"],study=r["OT_study"],signal=r["signal"],gene=g,L2G=l2.get(g),
                     max_liver_eQTL_H4=liver.get(g),GWAS_method=r["method"],GWAS_PIP=r["OT_PIP"]))
save("competing_genes.tsv",genes)
save("gtex_v10_liver.tsv",[r for r in read(OLD/"targets/liver_exact_all_genes.tsv") if r["rsid"]==rs])
fm=[]
for idx,tag,k in [(1494,"ALT",3),(7611,"AST",4)]:
    d=ROOT/"foodie82_unified_ld_20261113/loci"/str(idx)
    diag={r["metric"]:r["value"] for r in read(d/"susie/diagnostics.tsv")}
    cs=list(read(d/"susie/credible_sets.tsv"))
    v=next(r for r in cs if r["rsid"]==rs)
    lines=(d/f"finemap/output.cred{k}").read_text().splitlines()
    h=next(n for n,s in enumerate(lines) if s.startswith("index "))
    csrows=[r.split() for r in lines[h+1:] if r.strip()]
    ix=next(j for r in csrows for j,c in enumerate(r) if c==rs)
    fm.append(dict(trait=tag,**diag,target_SuSiE_PIP=v["pip"],target_SuSiE_CS=v["credible_set"],
              SuSiE_CS_n=sum(c["credible_set"]==v["credible_set"] for c in cs),min_abs_corr=v["min_abs_corr"],
              FINEMAP_MAP_k=k,MAP_model_p=lines[0].split()[-1],MAP_CS=lines[h].split()[ix],
              MAP_CS_n=sum(len(r)>ix and r[ix] not in {"NA","-","0"} for r in csrows)))
save("regional_qc.tsv",fm)
