#!/usr/bin/env python3
"""Collect native outputs and screen regional hits against verified FPraw BEDs."""
import csv
import gzip
import json
import sys
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path

from freeze import digest, read
from model_reader import model_result

PIP_GATE = 0.1


def validate(root, row):
    loc = root / "loci" / row["index"]
    result = {k: row[k] for k in ("index", "panel", "trait", "locus_id", "duplicate_input_panel")}
    result["prepared"] = (loc / "prepared.success").exists()
    if not result["prepared"]:
        result["state"] = "preparation_failed" if (loc / "preparation.failed").exists() else "preparation_missing"
        return result, None
    ids = (loc / "ld.snplist").read_text().splitlines()
    ld = json.loads((loc / "ld.log").read_text())
    if ld["n"] != 24986 or ld["variants"] != len(ids) or ld["method"] != "mean_imputed_centered_normalized_A1_dosage_Gram":
        result["state"] = "ld_qc_mismatch"
        return result, None
    result["n_ld"] = len(ids)
    models = {}
    for method in ("susie", "finemap"):
        try:
            pip, sets, meta = model_result(loc, method, ids)
        except (OSError, KeyError, ValueError) as exc:
            result[method + "_error"] = str(exc)
        else:
            models[method] = (pip, meta)
            result[method + "_converged"] = meta["converged"]
            result[method + "_cs_count"] = len(sets)
    result["state"] = "verified_dual_output" if len(models) == 2 else "missing_or_invalid_method"
    if "finemap" in models:
        p, m = models["finemap"]
        cap = m.get("posterior_at_cap")
        result.update(finemap_sum_pip=float(p.sum()), finemap_posterior_at_cap=cap,
                      finemap_cap_flag=bool(p.sum() >= 9.5 or (cap is not None and cap >= .9)),
                      finemap_cs_status=m.get("cs_status", "available_or_map_k0"))
    return result, models


def interval_index(root):
    cells = defaultdict(dict)
    for r in read(root / "footprints.tsv"):
        p = Path(r["path"])
        if digest(p) != r["sha256"]:
            raise ValueError(f"Footprint checksum changed: {p}")
        intervals = defaultdict(list)
        with p.open() as f:
            for line in f:
                chrom, start, end = line.split()
                intervals[chrom].append((int(start), int(end)))
        for chrom, regions in intervals.items():
            starts, ends = [], []
            for start, end in sorted(regions):
                if ends and start <= ends[-1]:
                    ends[-1] = max(ends[-1], end)
                else:
                    starts.append(start)
                    ends.append(end)
            cells[chrom][r["cell"]] = starts, ends
    return cells


def screen(root, row, status, models, footprint, ref, out):
    loc = root / "loci" / row["index"]
    susie, sm = models["susie"]
    finemap, fm = models["finemap"]
    select = set(susie[susie >= PIP_GATE].index) | set(finemap[finemap >= PIP_GATE].index)
    if not select:
        return 0
    fq = {r["rsid"]: r for r in read(loc / "frequency_qc.tsv") if r["rsid"] in select}
    chrom = "chr" + row["chrom"]
    count = 0
    for r in read(loc / "summary.tsv"):
        snp = r["rsid"]
        a1, a2 = r["allele1"], r["allele2"]
        if snp not in select or a1 not in "ACGT" or a2 not in "ACGT" or len(a1) != 1 or len(a2) != 1 or a1 == a2:
            continue
        pos = int(r["position"]) - 1
        cells = []
        for cell, (starts, ends) in footprint.get(chrom, {}).items():
            i = bisect_right(starts, pos) - 1
            if i >= 0 and pos < ends[i]:
                cells.append(cell)
        if not cells:
            continue
        fa = ref.base(chrom, pos)
        q = fq[snp]
        fp, sp = float(finemap[snp]), float(susie[snp])
        freq = float(q["absolute_difference"])
        mac = round(2 * 24986 * (1 - float(q["LD_missing_rate"])) * min(float(q["LD_A1_frequency"]), 1-float(q["LD_A1_frequency"])))
        f_ok = bool(fp >= PIP_GATE and fm["converged"] and not status["finemap_cap_flag"]
                    and status["finemap_cs_status"] != "map_model_file_missing")
        s_ok = bool(sp >= PIP_GATE and sm["converged"])
        flag = "screen_supported_requires_LD_GWAS_and_TF_review" if fa in {a1,a2} and freq <= .1 and mac >= 20 and (f_ok or s_ok) else "retain_for_QC_review"
        for cell in sorted(cells):
            out.writerow([row["index"],row["panel"],row["trait"],row["locus_id"],row["duplicate_input_panel"],snp,chrom,pos+1,
                          fa, a2 if fa == a1 else a1 if fa == a2 else "", a1,a2,r["beta"],r["se"],r["n"],r["p"],sp,fp,
                          sm["converged"],fm["converged"],status["finemap_cap_flag"],freq,mac,cell,flag])
            count += 1
    return count


class Reference:
    def __init__(self, path):
        self.file = Path(path).open("rb")
        self.index = {}
        with Path(path + ".fai").open() as f:
            for line in f:
                name, length, start, bases, width, *_ = line.split()
                self.index[name] = tuple(map(int, (length,start,bases,width)))

    def base(self, chrom, pos):
        length, start, bases, width = self.index[chrom]
        if not 0 <= pos < length:
            raise ValueError(f"Out-of-range site: {chrom}:{pos+1}")
        self.file.seek(start + (pos // bases) * width + pos % bases)
        return self.file.read(1).decode().upper()


def main(root, mode):
    manifest = read(root / "loci.tsv")
    if mode == "pilot":
        for r in read(root / "pilot.tsv"):
            status, _ = validate(root, manifest[int(r["index"])])
            print(json.dumps(status), flush=True)
            if status["state"] != "verified_dual_output":
                raise SystemExit("Pilot output validation failed")
        return
    output = root / "collection"
    output.mkdir()
    statuses = [validate(root, r)[0] for r in manifest]
    counts = Counter(r["state"] for r in statuses)
    columns = list(dict.fromkeys(k for r in statuses for k in r))
    with (output / "region_status.tsv").open("x") as f:
        w = csv.DictWriter(f, columns, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(statuses)
    (output / "summary.json").write_text(json.dumps(counts, indent=2) + "\n")
    if counts != {"verified_dual_output": 8304}:
        raise SystemExit("Incomplete or invalid regional outputs. See region_status.tsv.")
    ref_path = json.loads((root / "freeze.json").read_text())["fasta"]
    ref = Reference(ref_path)
    bed = interval_index(root)
    count = 0
    temp = output / "footprint_hits.tsv.gz.tmp"
    with gzip.open(temp,"wt") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow("index panel trait locus_id duplicate_input_panel rsid chr pos REF ALT effect_allele other_allele beta se n p susie_pip finemap_pip susie_converged finemap_search_converged finemap_cap_flag af_difference ld_mac cell screening_status".split())
        for row, status in zip(manifest, statuses):
            verified, models = validate(root, row)
            if verified != status:
                raise ValueError(f"Regional status changed during collection: {row['index']}")
            count += screen(root, row, status, models, bed, ref, writer)
    temp.rename(output / "footprint_hits.tsv.gz")
    (output / "screen_summary.json").write_text(json.dumps(dict(regions=len(statuses), hit_rows=count,
        pip_threshold=PIP_GATE, footprint_cell_contexts=21, variant_scope="SNVs"), indent=2) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2])
