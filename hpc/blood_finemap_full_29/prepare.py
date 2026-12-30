#!/usr/bin/env python3
"""Prepare every significant blood association region from raw beta/SE."""
import argparse
import csv
import gzip
import json
import math
from bisect import bisect_left, bisect_right, insort
from collections import Counter, defaultdict
from pathlib import Path

COMP = str.maketrans("ACGT", "TGCA")
FIELDS = ["rsid", "chromosome", "position", "allele1", "allele2", "maf", "beta", "se", "p", "n", "z", "effect_allele_frequency", "source_n", "source_position_hg19", "source_allele1", "source_allele0", "source_beta", "info"]
MANIFEST = ["task_id", "trait", "locus_id", "chrom", "start", "end", "lead_variant", "lead_position", "lead_p", "lead_log10p", "n_variants_raw"]


def write_tsv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def orientation(a1, a2, b1, b2, frequency=None, reference_frequency=None):
    pairs = [(a1,a2), (a1.translate(COMP),a2.translate(COMP))]
    options = set()
    for pair in pairs:
        if pair == (b1,b2):
            options.add(1)
        if pair == (b2,b1):
            options.add(-1)
    if frequency is not None:
        options = {s for s in options if abs((frequency if s==1 else 1-frequency)-reference_frequency) < 0.1}
    return next(iter(options)) if len(options)==1 else None


def reference(args):
    records = {}
    qc = Counter()
    with args.snp_info.open() as new, args.hg19_info.open() as old:
        old_header = old.readline().split()
        for row in csv.DictReader(new, delimiter="\t"):
            original = dict(zip(old_header, old.readline().split()))
            if row["ID"] != original.get("ID"):
                raise ValueError("Reference SNP order mismatch")
            a1,a2 = row["A1"], row["A2"]
            pos, chrom = int(row["PhysPos"]), int(row["Chrom"])
            if len(a1)!=1 or len(a2)!=1 or a1 not in "ACGT" or a2 not in "ACGT" or pos<=0:
                qc["non_snv_or_unmapped"] += 1
                continue
            if row["ID"] in records:
                raise ValueError("Duplicate eigen reference ID")
            records[row["ID"]] = (chrom, int(original["PhysPos"]), pos, a1, a2, float(row["A1Freq"]))
        if old.readline():
            raise ValueError("Reference row count mismatch")
    out = args.root / "reference"
    out.mkdir(parents=True, exist_ok=True)
    # Whole reference allele pairs are retained. MAF/QC is applied to GWAS and
    # the actual PLINK genotypes, not solely to the separate 10K eigen panel.
    for chrom in range(1,23):
        seen = set()
        frequencies = {}
        with (args.root / "frequencies" / f"chr{chrom}.frq").open() as handle:
            next(handle)
            for line in handle:
                c, snp, a1, a2, f, nchrobs = line.split()
                if f != "NA":
                    frequencies[snp] = (a1, a2, float(f))
        with Path(args.ld_pattern.format(chrom=chrom)+".bim").open() as handle, gzip.open(out/f"chr{chrom}.tsv.gz", "wt") as dest:
            dest.write("rsid\tchrom\tpos19\tpos38\ta1\ta2\tfrequency\n")
            for line in handle:
                c,snp,cm,pos,a1,a2 = line.split()
                r = records.get(snp)
                if not r or r[0]!=int(c) or r[2]!=int(pos):
                    continue
                if snp in seen:
                    raise ValueError(f"Duplicate PLINK ID {snp}")
                seen.add(snp)
                # Direct allele agreement resolves metadata coding; frequency
                # disambiguates source GWAS strand at preparation time.
                if (r[3],r[4]) == (a1,a2):
                    sign=1
                elif (r[3],r[4]) == (a2,a1):
                    sign=-1
                else:
                    sign=orientation(r[3],r[4],a1,a2)
                if sign is None:
                    qc["reference_allele_mismatch"] += 1
                    continue
                observed = frequencies.get(snp)
                if observed is None:
                    qc["missing_25k_frequency"] += 1
                    continue
                if observed[:2] == (a1, a2):
                    freq = observed[2]
                elif observed[:2] == (a2, a1):
                    freq = 1 - observed[2]
                else:
                    raise ValueError(f"PLINK frequency allele mismatch: {snp}")
                if not 0.01 < freq < 0.99:
                    qc["ld_maf"] += 1
                    continue
                dest.write(f"{snp}\t{chrom}\t{r[1]}\t{r[2]}\t{a1}\t{a2}\t{freq}\n")
                qc["retained"] += 1
        print(f"reference chromosome {chrom} complete", flush=True)
    (out/"qc.json").write_text(json.dumps(dict(qc),indent=2)+"\n")


def regions(rows, flank):
    """Greedy association seeds, then merge every overlapping seed window.

    Seeds are operational region labels, not claims of conditional independence.
    No midpoint splitting or maximum-width truncation is performed.
    """
    selected = defaultdict(list)
    significant = [r for r in rows if r[8] < 5e-8]
    for r in sorted(significant, key=lambda r:(-abs(r[10]), r[1], r[2])):
        centers=selected[r[1]]
        i=bisect_left(centers,r[2])
        if (i and r[2]-centers[i-1]<=flank) or (i<len(centers) and centers[i]-r[2]<=flank):
            continue
        insort(centers,r[2])
    result=[]
    for chrom,centers in sorted(selected.items()):
        for center in centers:
            start,end=max(1,center-flank),center+flank
            if result and result[-1][0]==chrom and start<=result[-1][2]:
                result[-1][2]=max(end,result[-1][2])
            else:
                result.append([chrom,start,end])
    return result


def trait(args):
    with args.traits.open() as handle:
        item=next(r for r in csv.DictReader(handle,delimiter="\t") if int(r["task_id"])==args.task_id)
    name=item["trait"]
    basename=Path(item["source_file"]).name.replace(".gwas_munged.all.sumstats.gz", ".hg19.BOLT.txt")
    source=args.source_root/basename
    ref={}
    for chrom in range(1,23):
        with gzip.open(args.root/"reference"/f"chr{chrom}.tsv.gz","rt") as handle:
            next(handle)
            for line in handle:
                s,c,p19,p38,a1,a2,f=line.rstrip().split("\t")
                ref[s]=(int(c),int(p19),int(p38),a1,a2,float(f))
    retained={}
    conflicted=set()
    qc=Counter()
    source_n=Counter()
    with source.open() as handle:
        for row in csv.DictReader(handle,delimiter="\t"):
            qc["source_rows"]+=1
            source_n[row["N"]]+=1
            snp=row["SNP"]
            r=ref.get(snp)
            if not r:
                qc["not_in_matched_reference"]+=1
                continue
            try:
                c,p19=int(row["CHR"]),int(row["BP"])
                f,b,se,p,info=[float(row[k]) for k in ("A1FREQ","BETA","SE","P_BOLT_LMM","INFO")]
            except ValueError:
                qc["invalid_numeric"]+=1
                continue
            if not all(math.isfinite(x) for x in (f,b,se,p,info)) or se<=0 or not 0<=p<=1:
                qc["invalid_numeric"]+=1
                continue
            if c!=r[0] or p19!=r[1]:
                qc["coordinate_mismatch"]+=1
                continue
            if c==6 and (28_477_797<=p19<=33_448_354 or 25_000_000<=r[2]<=34_000_000):
                qc["mhc"]+=1
                continue
            if info<=0.9 or not 0.01<f<0.99:
                qc["info_or_maf"]+=1
                continue
            a1,a2=row["ALLELE1"].upper(),row["ALLELE0"].upper()
            sign=orientation(a1,a2,r[3],r[4],f,r[5])
            if sign is None:
                qc["allele_or_frequency_unresolved"]+=1
                continue
            value=(snp,c,r[2],r[3],r[4],min(f,1-f),sign*b,se,p,408112,sign*b/se,
                   f if sign==1 else 1-f,row["N"],p19,a1,a2,b,info)
            if snp in conflicted:
                continue
            if snp in retained:
                if retained[snp] == value:
                    qc["identical_duplicates_collapsed"]+=1
                else:
                    retained.pop(snp)
                    conflicted.add(snp)
                    qc["conflicting_ids_excluded"]+=1
                continue
            retained[snp]=value
    del ref
    data=sorted(retained.values(),key=lambda r:(r[1],r[2],r[0]))
    del retained
    qc["retained_variants"]=len(data)
    qc["significant_variants"]=sum(r[8]<5e-8 for r in data)
    bychr=defaultdict(list)
    for r in data:
        bychr[r[1]].append(r)
    manifests=[]
    chr_positions = {c: [r[2] for r in rows] for c, rows in bychr.items()}
    for index,(chrom,start,end) in enumerate(regions(data,args.flank)):
        chromdata=bychr[chrom]
        positions=chr_positions[chrom]
        rows=chromdata[bisect_left(positions,start):bisect_right(positions,end)]
        lead=max(rows,key=lambda r:abs(r[10]))
        locus=f"{name}_chr{chrom}_{start}_{end}"
        locdir=args.root/"loci"/locus
        locdir.mkdir(parents=True,exist_ok=True)
        with (locdir/"summary.raw.tsv").open("w") as handle:
            writer=csv.writer(handle,delimiter="\t",lineterminator="\n")
            writer.writerow(FIELDS)
            writer.writerows(rows)
        (locdir/"variants.extract").write_text("".join(r[0]+"\n" for r in rows))
        manifests.append(dict(zip(MANIFEST,[index,name,locus,chrom,start,end,lead[0],lead[2],lead[8],
                                         -math.log10(max(lead[8],1e-300)),len(rows)])))
    write_tsv(args.root/"trait_manifests"/f"{name}.tsv",manifests,MANIFEST)
    # All matched variants remain available for boundary expansion and audits.
    (args.root/"harmonized").mkdir(exist_ok=True)
    with gzip.open(args.root/"harmonized"/f"{name}.tsv.gz","wt") as handle:
        writer=csv.writer(handle,delimiter="\t",lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(data)
    qc["regions"]=len(manifests)
    qc["regions_over_30000"]=sum(r["n_variants_raw"]>30000 for r in manifests)
    qpath=args.root/"qc"/f"{name}.json"
    qpath.parent.mkdir(exist_ok=True)
    qpath.write_text(json.dumps(dict(trait=name,source=str(source),source_n=dict(source_n),analysis_n=408112,counts=dict(qc)),indent=2)+"\n")
    print(name,dict(qc),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=["reference","trait"])
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--traits",type=Path)
    p.add_argument("--task-id",type=int)
    p.add_argument("--flank",type=int,default=1_000_000)
    p.add_argument("--source-root",type=Path,default=Path("/__vartfbridge__/shared/GWAS_summary_download/ZJX/deMHC"))
    p.add_argument("--snp-info",type=Path,default=Path("/__vartfbridge__/work/GCTB/hg38_13M_eigen_coordinate_view_20260902/snp.info"))
    p.add_argument("--hg19-info",type=Path,default=Path("/__vartfbridge__/shared/databases/GCTB/hg19/eigen/snp.info"))
    p.add_argument("--ld-pattern",default="/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr{chrom}_GEL")
    a=p.parse_args()
    a.root.mkdir(parents=True,exist_ok=True)
    reference(a) if a.stage=="reference" else trait(a)


if __name__=="__main__":
    main()
