"""Freeze the selected trait and original allele-level FOODIE and QC evidence."""
import csv
import gzip
import hashlib
import json
from pathlib import Path

root = Path.cwd()
base = root.parent
audit = base / "foodie210_erythroid14_ld_audit_20261113/inventory"
frozen = base / "foodie210_evidence_tiers_20261106/small/all210_readable_summary.tsv"
annot = base / "foodie_three_cell_20261020/input/K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz"

def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

def write(path, rows):
    with path.open("x") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

selected = [x for x in read(audit / "candidate_trait_ld_overlay.tsv") if x["selected_trait"] == "True"]
candidates = {x["variant_key"]: x for x in read(frozen)}
assert len(selected) == len(candidates) == len({x["variant_key"] for x in selected}) == 210
sources = {x["locus_id"]: x for x in read(audit / "panel_ld_inventory.tsv")}
with gzip.open(annot, "rt") as fh:
    fp = {x["footprint_id"]: (x["Chrom"], int(x["Start"]), int(x["End"]))
          for x in csv.DictReader(fh, delimiter="\t")}
reuse = {Path(x["source"]).name: "three/" + x["trait"] for x in read(base / "k562_three_rsparsepro_20261125/cases.tsv")}
irf = json.loads((base / "rs563995_irf_rsparsepro_20261125/fit_inputs.json").read_text())
reuse[Path(irf["source"]).name] = "irf"
regions = {}
for x in selected:
    key = x["variant_key"]
    c = candidates[key]
    chrom, pos, alleles = key.split(":")
    name = c["raw_FP_ids"]
    fchrom, start, end = fp[name]
    assert fchrom == "chr" + chrom and start < int(pos) <= end
    assert c["selected_trait"] == x["trait"] and x["rsid"] == c["rsid"]
    x.update(fp_id=name, fp_start0=start, fp_end0=end)
    locus = x["locus_id"]
    loc = sources[locus]
    assert loc["trait"] == x["trait"] and loc["ld_status"] == x["ld_status"] == "verified_unified"
    src = Path(loc["source_region"])
    assert (src/"ld.ld").resolve() == Path(loc["ld_source"]).resolve()
    n = int(loc["finemap_variants"])
    regions[locus] = dict(locus=locus, trait=x["trait"], source=str(src), n=n, reuse=reuse.get(locus,""))
assert len(regions) == 185 and set(reuse) <= regions.keys()
write(root / "targets.tsv", selected)
write(root / "regions.tsv", sorted(regions.values(), key=lambda x: x["n"]))
(root/"source_hashes.json").write_text(json.dumps({str(p): hashlib.sha256(p.read_bytes()).hexdigest()
    for p in (frozen, annot, audit/"candidate_trait_ld_overlay.tsv", audit/"panel_ld_inventory.tsv")}, indent=2))
