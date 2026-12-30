#!/usr/bin/env python3
"""Compare a small raw-file fingerprint with all 29 official UKB releases."""
import argparse
import concurrent.futures
import csv
import io
import json
import shlex
import subprocess
import urllib.request
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    remote = '''import csv,json
from pathlib import Path
p=Path("/__vartfbridge__/work/blood_29_finemap_compare_hg38_20260903/run_metadata/traits_29.tsv")
result=[]
for r in csv.DictReader(p.open(),delimiter="\\t"):
 s=Path("/__vartfbridge__/shared/GWAS_summary_download/ZJX/deMHC")/Path(r["source_file"]).name.replace(".gwas_munged.all.sumstats.gz",".hg19.BOLT.txt")
 with s.open() as h:
  rows=csv.DictReader(h,delimiter="\\t")
  first=[next(rows) for _ in range(3)]
 result.append(dict(task_id=int(r["task_id"]),trait=r["trait"],source_file=str(s),first=first))
print(json.dumps(result))'''
    raw = subprocess.check_output(["ssh", "-o", "BatchMode=yes", "-o", "ControlMaster=no", "-o", "ControlPath=none",
                                   "cluster.invalid", "python3 -c " + shlex.quote(remote)], text=True)
    sources = json.loads(raw)

    def audit(row):
        accession = f"GCST{90002379 + row['task_id']}"
        api = f"https://www.ebi.ac.uk/gwas/rest/api/studies/{accession}"
        url = f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/{accession}/{accession}_buildGRCh37.tsv"
        with urllib.request.urlopen(api, timeout=60) as handle:
            study = json.load(handle)
        request = urllib.request.Request(url, headers={"Range": "bytes=0-12000"})
        with urllib.request.urlopen(request, timeout=60) as handle:
            snippet = handle.read(12000).decode()
        official = {r["variant_id"]:r for r in csv.DictReader(io.StringIO(snippet.rsplit("\n",1)[0]), delimiter="\t")}
        matches = []
        for source in row["first"]:
            other = official.get(source["SNP"], {})
            equal = (other.get("effect_allele") == source["ALLELE1"] and
                     other.get("other_allele") == source["ALLELE0"] and
                     other.get("base_pair_location") == source["BP"] and
                     all(float(other.get(a, "nan")) == float(source[b]) for a,b in
                         [("beta","BETA"),("standard_error","SE"),("effect_allele_frequency","A1FREQ"),("p_value","P_BOLT_LMM")]))
            matches.append(dict(rsid=source["SNP"], matches=equal))
        n = [a["numberOfIndividuals"] for a in study["ancestries"] if a["type"] == "initial"]
        result = dict(trait=row["trait"], source_file=row["source_file"], accession=accession,
            catalog_trait=study["diseaseTrait"]["trait"], cohort=study["cohort"], initial_n=n,
            file_source_n=row["first"][0]["N"], fingerprint_matches=matches, api=api, summary_url=url,
            passed=all(m["matches"] for m in matches) and n==[408112] and study["cohort"]=="UKB")
        print(row["trait"], result["passed"], flush=True)
        return result

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        result = list(pool.map(audit, sources))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    if not all(r["passed"] for r in result):
        raise SystemExit("Source audit failed; inspect before submission")


if __name__ == "__main__":
    main()
