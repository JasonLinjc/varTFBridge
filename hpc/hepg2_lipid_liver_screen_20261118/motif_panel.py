"""Screen fixed SNP-spanning REF/ALT alignments within each raw footprint."""
import collections
import csv
import gzip
import subprocess
import sys
from pathlib import Path

import numpy as np

from helpers import BASE, chr_sequence, read, write
from run_motif_perturbation_pilot import load_pwms

JASPAR = BASE / "TFBS_calling_benchmarking/JASPAR2026"
PREFIX = "JASPAR2026_CORE_vertebrates_non-redundant_pfms"
PROJECT = Path("/__vartfbridge__/work/varTFBridge")
ANNOT = PROJECT / "foodie_three_cell_20261020/results/HepG2_motifs/HepG2.new_FOODIE_footprint_TF_motif_assignments.tsv.gz"


def main(hits, out, fimo):
    unique = {r["variant_key"]: r for r in read(hits)}
    by_chrom = collections.defaultdict(list)
    for key, r in sorted(unique.items()):
        by_chrom[r["chrom"]].append((int(r["pos"])-1, key))
    sites = {}
    with gzip.open(ANNOT, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            start, end = int(r["Start"]), int(r["End"])
            for snp, key in by_chrom[r["Chrom"]]:
                if start <= snp < end:
                    sites[f"fp{len(sites)}"] = (key, snp, start, end, r)
    assert {x[0] for x in sites.values()} == set(unique)
    seqs = {}
    with (out/"alleles.fa").open("x") as f:
        for site, (key, snp, start, end, r) in sites.items():
            v = unique[key]
            seq = chr_sequence(v["chrom"], start-10, end+10)
            offset = snp-start+10
            assert seq[offset] == v["ref"]
            seqs[site] = seq
            alt = seq[:offset]+v["alt"]+seq[offset+1:]
            f.write(f">{site}_REF\n{seq}\n>{site}_ALT\n{alt}\n")
    if not sites:
        return
    with (out/"fimo.tsv").open("x") as f:
        subprocess.run([*fimo, "--text", "--thresh", "0.01", str(JASPAR/(PREFIX+"_meme.txt")),
                        str(out/"alleles.fa")], check=True, stdout=f)
    scores = {}
    for r in read(out/"fimo.tsv"):
        if not r["motif_id"] or r["motif_id"].startswith("#"):
            continue
        scores[r["motif_id"], int(r["start"])-1, int(r["stop"]), r["strand"], r["sequence_name"]] = float(r["p-value"])
    pfm = JASPAR/(PREFIX+"_jaspar.txt")
    panel = dict(l[1:].split(maxsplit=1) for l in pfm.read_text().splitlines() if l.startswith(">"))
    matrices = load_pwms(pfm, panel)
    metadata = {r["matrix_id"]: r for r in read(JASPAR/"ultimate_metadata_table_CORE.tsv")}
    alignments, results = [], []
    for site, (key,snp,start,end,r) in sites.items():
        v = unique[key]
        left = start-10
        offset = snp-left
        seq = seqs[site]
        codes = np.array(["ACGT".find(b) for b in seq])
        alt = "ACGT".index(v["alt"])
        rows = []
        for profile, pwm in matrices.items():
            width = len(pwm)
            consensus = pwm.max(axis=1).sum()
            scale = np.ptp(pwm, axis=1).max()
            for a in range(max(0,offset-width+1), min(offset,len(seq)-width)+1):
                b = a+width
                bases = codes[a:b]
                if np.any(bases<0):
                    continue
                for strand, m in (("+",pwm),("-",pwm[::-1,::-1])):
                    ps = [scores.get((profile,a,b,strand,f"{site}_{al}"),1.0) for al in ("REF","ALT")]
                    ref_bits = float(m[np.arange(width),bases].sum())
                    change = float(m[offset-a,alt]-m[offset-a,codes[offset]])
                    alt_bits = ref_bits+change
                    raw = start<=left+a and left+b<=end
                    effect = abs(change/scale)>=.1 and max(ref_bits,alt_bits)/consensus>=.5
                    rows.append(dict(variant_key=key,rsid=v["rsid"],footprint_id=r["footprint_id"],
                                     profile=profile,tf=panel[profile],species=metadata.get(profile,{}).get("species"),
                                     family=metadata.get(profile,{}).get("family"),start0=left+a,end0=left+b,strand=strand,
                                     raw_contained=raw,delta_bits=change,modulation=change/scale,
                                     ref_p=ps[0] if ps[0]<1 else None,alt_p=ps[1] if ps[1]<1 else None,
                                     min_p=min(ps),pwm_pass=effect,strict_pass=effect and min(ps)<=1e-5))
        for raw in (True,False):
            sub = [x for x in rows if x["raw_contained"]==raw]
            ranked = sorted((x for x in sub if x["pwm_pass"]), key=lambda x:(x["min_p"],-abs(x["modulation"])))
            alignments.extend(x for x in ranked if x["strict_pass"])
            best = ranked[0] if ranked else {}
            results.append(dict(variant_key=key,rsid=v["rsid"],footprint_id=r["footprint_id"],
                                chrom=v["chrom"],start0=start,end0=end,original_tf=r["primary_TF"],
                                raw_contained=raw,alignments=len(sub),pwm_pass=len(ranked),
                                strict_pass=sum(x["strict_pass"] for x in ranked),
                                best_tf=best.get("tf"),best_profile=best.get("profile"),best_species=best.get("species"),
                                best_delta_bits=best.get("delta_bits"),best_ref_p=best.get("ref_p"),
                                best_alt_p=best.get("alt_p"),best_min_p=best.get("min_p")))
    write(out/"motif_summary.tsv", results)
    write(out/"passing_motifs.tsv", alignments, list(rows[0]))


if __name__ == "__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:])
