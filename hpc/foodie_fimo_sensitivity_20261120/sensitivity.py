"""Compare reported FIMO site thresholds on archived directly overlapping allele scores."""
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path

out = Path(__file__).resolve().parent / "collection"
out.mkdir(exist_ok=True)
root = out.parent.parent
base = root / "all_candidate_fp_peak_motifs_20261120"
cuts = (1e-5, 1e-4, 1e-3)


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as f:
        yield from csv.DictReader(f, delimiter="\t")


def writer(stream, fields):
    result = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
    result.writeheader()
    return result


def save(name, data):
    with (out / name).open("w") as stream:
        w = writer(stream, list(data[0]))
        w.writerows(data)


def read_centers(path):
    hits = defaultdict(dict)
    for r in rows(path):
        if r["stage"] == "center":
            key = (r["ctx"], r["profile"], int(r["start0"]), int(r["end0"]), r["strand"])
            hits[key][r["allele"]] = (float(r["p"]), float(r["score"]))
    return hits


def contains(left, right, start, end):
    return left < start < right if start == end else left <= start and end <= right


def crossing(ref, alt, threshold):
    if ref <= threshold < alt:
        return "loss"
    if alt <= threshold < ref:
        return "gain"
    return ""


variants = {r["id"]: r for r in rows(base / "collection/variant_summary.tsv")}
edges = {t: defaultdict(set) for t in cuts}
human = {t: defaultdict(set) for t in cuts}
score2 = {t: set() for t in cuts}
indels = {t: set() for t in cuts}
header = ("threshold id rsid cell tf profile species start end strand fp_start fp_end "
          "peak_start peak_end file direction nrdb_ref_p nrdb_alt_p uniform_ref_p uniform_alt_p "
          "nrdb_delta_score uniform_delta_score").split()
with gzip.open(out / "snv_sites.tsv.gz", "wt") as stream:
    w = writer(stream, header)
    for suffix in ("", "_extra", "_held"):
        branch = base.with_name(base.name + suffix)
        profiles = json.loads((branch / "profiles.json").read_text())
        tracks = defaultdict(set)
        for r in json.loads((branch / "pairs.json").read_text()):
            if r["id"] in variants and not r["id"].endswith("_NA"):
                tracks[r["center"], r["tf"]].add((r["id"], r["cell"], int(r["fp_start"]),
                    int(r["fp_end"]), int(r["start"]), int(r["end"]), r["file"]))
        for i in range(64):
            scans = [read_centers(branch / "parts" / f"{j}.tsv.gz") for j in (i, i + 64)]
            # Indel coordinates can collapse. Keep minimum direct P per allele in
            # each peak/footprint/profile by revisiting the archived allele-space rows.
            minima = defaultdict(dict)
            for bg, j in enumerate((i, i + 64)):
                for r in rows(branch / "parts" / f"{j}.tsv.gz"):
                    if r["stage"] != "center" or float(r["p"]) > max(cuts):
                        continue
                    m = r["profile"]
                    for tr in tracks[r["ctx"], profiles[m]["tf"]]:
                        k, cell, l, h, pl, ph, _ = tr
                        _, _, ref, alt = k.split("_")
                        if len(ref) == len(alt):
                            continue
                        s, e = int(r["start0"]), int(r["end0"])
                        if contains(l,h,s,e) and contains(pl,ph,s,e):
                            group = minima[tr, m]
                            a = (bg, r["allele"])
                            group[a] = min(group.get(a, 1), float(r["p"]))
            for (tr, m), pp in minima.items():
                for t in cuts:
                    d = [crossing(pp.get((b,"R"),1), pp.get((b,"A"),1), t) for b in (0,1)]
                    if d[0] and d[0] == d[1]:
                        indels[t].add(tr[0])
            for key in scans[0].keys() & scans[1].keys():
                ctx, m, s, e, strand = key
                sets = [scan[key] for scan in scans]
                if any("R" not in d or "A" not in d for d in sets):
                    continue
                pr, pa, ur, ua = [d[a][0] for d in sets for a in ("R","A")]
                delta = [d["A"][1] - d["R"][1] for d in sets]
                tf, species = profiles[m]["tf"], profiles[m]["species"]
                for t in cuts:
                    direction = crossing(pr, pa, t)
                    if not direction or direction != crossing(ur, ua, t):
                        continue
                    for k, cell, l, h, pl, ph, file in tracks[ctx, tf]:
                        ref, alt = k.split("_")[2:]
                        if len(ref) != 1 or len(alt) != 1 or not contains(l,h,s,e) or not contains(pl,ph,s,e):
                            continue
                        edge = (cell, tf, direction)
                        edges[t][k].add(edge)
                        if min(map(abs, delta)) >= 2:
                            score2[t].add(k)
                        if cell in ("K562","HepG2","GM12878") and ("Homo sapiens" in species or species=="human_TF_mapping"):
                            human[t][k].add(edge)
                        w.writerow(dict(zip(header,(t,k,variants[k]["rsid"],cell,tf,m,species,s,e,strand,l,h,pl,ph,file,direction,pr,pa,ur,ua,*delta))))
fits = {t: [] for t in cuts}
for r in rows(root / "foodie82_finemap_cells_20261120/collection/priority_cell_hits.tsv.gz"):
    k = r["variant_key"].replace(":","_").replace(">","_")
    for t in cuts:
        matched = sorted((tf, d) for c, tf, d in human[t].get(k, set()) if c == r["cell"])
        if matched and float(r["finemap_pip"]) >= .5:
            fits[t].append(dict(threshold=t, id=k, motifs=";".join("/".join(x) for x in matched), **r))
sets = {t: set(edges[t]) for t in cuts}
high = {t: {r["id"] for r in fits[t]} for t in cuts}
old = cuts[0]
assert sets[old] == {r["id"] for r in rows(base / "collection/both_background_variants.tsv")}
assert high[old] == {r["id"] for r in rows(base / "collection/high_PIP_priority_cell.tsv")}
assert indels[old] == {r["id"] for r in rows(base / "collection/indel_variants.tsv") if r["interval_event_both_backgrounds"]}
save("summary.tsv", [dict(threshold=t, snv=len(sets[t]), new_vs_strict=len(sets[t]-sets[old]),
    strict_not_crossing=len(sets[old]-sets[t]), cumulative=len(set.union(*(sets[p] for p in cuts if p<=t))),
    delta_score_ge2=len(score2[t]), atlas984=sum("all984.tsv" in variants[k]["sources"] for k in sets[t]),
    high_priority_cell=len(high[t]), high_new_vs_strict=len(high[t]-high[old]),
    high_cumulative=len(set.union(*(high[p] for p in cuts if p<=t))), indels=len(indels[t])) for t in cuts])
save("priority_cell_fits.tsv", [r for t in cuts for r in fits[t]])
save("variant_thresholds.tsv", [dict(id=k,rsid=v["rsid"], **{f"TF_{t:g}":";".join("/".join(e) for e in sorted(edges[t].get(k, []))) for t in cuts},
    **{f"indel_{t:g}": k in indels[t] for t in cuts}) for k,v in variants.items()])
