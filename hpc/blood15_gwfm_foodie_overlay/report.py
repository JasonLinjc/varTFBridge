"""Validate joins and publish compact per-trait and priority-cell evidence tables."""
import csv
from collections import Counter
from pathlib import Path

base = Path(__file__).resolve().parent
out = base / "report"
out.mkdir(exist_ok=True)


def records(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, rows, fields):
    with (out / name).open("x") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


rows = records(base / "candidate_overlay.tsv")
keys = [(r["trait"],r["variant_key"],r["fit"]) for r in rows]
assert len(set(keys)) == len(keys)
assert all(r["effect_allele"] in (r["ref"],r["alt"]) for r in rows)
priority = records(base/"priority_cell_overlay.tsv")
summaries = []
for trait in sorted({r["trait"] for r in rows}):
    rr = [r for r in rows if r["trait"] == trait]
    matches = [r for r in rr if r["gctb_status"]=="matched"]
    triples = [r for r in rr if r["three_ge05"]=="True"]
    pending = all(r["gctb_status"]=="pending_export" for r in rr)
    summaries.append(dict(trait=trait,status="pending_GWFM_export" if pending else "compared",
        fit_variants=len(rr),unique_variants=len({r["variant_key"] for r in rr}),
        gctb_matched=len(matches) if not pending else "",gctb_original=sum(r["gctb_source"]=="input_ma_record" for r in matches) if not pending else "",
        susie_converged_matched=sum(r["susie_use"]=="True" for r in rr),
        both_regional_ge05=sum(r["regional_both_ge05"]=="True" for r in rr),
        three_ge05=len(triples) if not pending else "",
        three_ge05_priority_cell=len({(r["fit"],r["variant_key"]) for r in priority if r["trait"]==trait and r["three_ge05"]=="True"}) if not pending else ""))
write("trait_counts.tsv",summaries,list(summaries[0]))
fields="source_code trait locus_id variant_key rsid cell cell_role finemap_pip finemap_map_cs susie_pip_reported susie_use susie_cs susie_region_flags susie_rss gctb_status gctb_pip gctb_rhat gctb_rhat_flag gctb_skeptical gctb_cs_id_size_unconverged gctb_source gctb_global_flags gctb_nonfinite_parameter_sd prior_qc frozen_candidate_qc three_ge05 network_pairs FIMO_1e-05 FIMO_0.0001 FIMO_0.001".split()
write("priority_cells_completed.tsv",[r for r in priority if r["gctb_status"]!="pending_export"],fields)
write("three_methods_ge05.tsv",[r for r in rows if r["three_ge05"]=="True"],"source_code trait locus_id variant_key rsid footprint_cells priority_cells finemap_pip finemap_map_cs susie_pip_reported susie_cs susie_region_flags susie_rss gctb_pip gctb_rhat gctb_rhat_flag gctb_skeptical gctb_cs_id_size_unconverged gctb_source gctb_global_flags gctb_nonfinite_parameter_sd prior_qc frozen_candidate_qc".split())
