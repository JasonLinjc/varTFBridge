"""Record exact GTEx Liver associations, transcript context and liver loop partners."""
import collections
import csv
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

import pyarrow as pa
import pyarrow.dataset as ds

from helpers import BASE, QTL_ROOT, read, write

PROJECT = Path("/__vartfbridge__/work/varTFBridge")
LOOPS = PROJECT / "rs13066793_rs548069293_liver_followup_20261113/contacts/ENCFF961GKA.bedpe.gz"
GTF = BASE / "databases/gencode/v49_hg38/gencode.v49.annotation.gtf"
EQTL = QTL_ROOT / "GTEx_Analysis_v10_eQTL_updated"
FIELDS = ["variant_id","gene_id","pval_nominal","slope","slope_se"]


def main(hits, out):
    variants = {r["variant_key"]:r for r in read(hits)}
    by_chrom = collections.defaultdict(list)
    for k, r in sorted(variants.items()):
        by_chrom[r["chrom"]].append((k,int(r["pos"])-1))
    genes = {}
    with gzip.open(EQTL/"Liver.v10.eGenes.txt.gz","rt") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            if r["gene_chr"] in by_chrom:
                genes[r["gene_id"]] = r
    sig = ds.dataset(EQTL/"Liver.v10.eQTLs.signif_pairs.parquet",format="parquet").to_table(
        columns=["variant_id","gene_id"],filter=ds.field("variant_id").isin(pa.array(list(variants))))
    significant = {(r["variant_id"],r["gene_id"]) for r in sig.to_pylist()}
    rows = []
    for chrom, sites in by_chrom.items():
        path = QTL_ROOT/"GTEx_Analysis_v10_eQTL_all_associations"/f"Liver.v10.allpairs.{chrom}.parquet"
        table = ds.dataset(path,format="parquet").to_table(
            columns=FIELDS,filter=ds.field("variant_id").isin(pa.array([k for k,_ in sites])))
        for r in table.to_pylist():
            k = r["variant_id"]
            gene = genes.get(r["gene_id"],{})
            rows.append(dict(r,rsid=variants[k]["rsid"],gene=gene.get("gene_name"),liver_gene_q=gene.get("qval"),
                             liver_significant=(k,r["gene_id"]) in significant))
    assert len(rows)==len({(r["variant_id"],r["gene_id"]) for r in rows})
    assert significant <= {(r["variant_id"],r["gene_id"]) for r in rows}
    write(out/"liver_exact_all_genes.tsv",rows,[*FIELDS,"rsid","gene","liver_gene_q","liver_significant"])
    promoters = collections.defaultdict(list)
    scope = []
    for line in GTF.open():
        if line.startswith("#"):
            continue
        c,_,kind,a,b,_,strand,_,attr = line.rstrip().split("\t")
        if c not in by_chrom or kind not in ("transcript","exon","CDS","UTR"):
            continue
        a,b = int(a)-1,int(b)
        if kind=="transcript" or any(a<=p<b for _,p in by_chrom[c]):
            attrs = dict(re.findall(r'(\w+) "([^"]+)"',attr))
            if kind=="transcript":
                promoters[c].append((a if strand=="+" else b-1,attrs["gene_name"],attrs["gene_id"]))
            for k,p in by_chrom[c]:
                if a<=p<b:
                    scope.append(dict(variant_key=k,rsid=variants[k]["rsid"],feature=kind,
                                      gene=attrs["gene_name"],gene_id=attrs["gene_id"],
                                      transcript=attrs.get("transcript_id"),gene_type=attrs["gene_type"],
                                      transcript_type=attrs.get("transcript_type"),start0=a,end0=b,strand=strand))
    write(out/"transcript_scope.tsv",scope,["variant_key","rsid","feature","gene","gene_id","transcript",
                                           "gene_type","transcript_type","start0","end0","strand"])
    meta = json.loads(LOOPS.with_name("ENCFF961GKA.json").read_text())
    assert hashlib.md5(LOOPS.read_bytes()).hexdigest()==meta["md5sum"] and meta["assembly"]=="GRCh38"
    contacts=[]
    with gzip.open(LOOPS,"rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            r=line.rstrip().split("\t")
            for (c,a,b),(tc,x,y) in ((r[:3],r[3:6]),(r[3:6],r[:3])):
                a,b,x,y=map(int,(a,b,x,y))
                for k,p in by_chrom[c]:
                    if not a<=p<b:
                        continue
                    g=sorted({f"{name}|{gid}" for tss,name,gid in promoters[tc] if x<tss+2001 and tss-2000<y})
                    contacts.append(dict(variant_key=k,rsid=variants[k]["rsid"],anchor=f"{c}:{a}-{b}",
                                         partner=f"{tc}:{x}-{y}",promoter_genes_2kb=";".join(g),observed=r[11]))
    write(out/"liver_hic_exact.tsv",contacts,["variant_key","rsid","anchor","partner","promoter_genes_2kb","observed"])


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
