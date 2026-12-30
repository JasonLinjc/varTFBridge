"""Assemble an additive, per-frozen-record overlay from restricted-size HPC summaries."""

import csv, hashlib, json, math, sys, collections
from pathlib import Path

Q = Path(__file__).resolve().parents[1]
root = Q.parents[1]
ms = root / "manuscript/foodie_integrative_analysis_20261123"
S = ms / "supplementary_tables"
R = root / "reports/k562_210_rsparsepro_20261125"
a = Q / "small"
gctb_path = (
    root
    / "manuscript/foodie_integrative_analysis_20261110/figures_2_3/Figure_3_region_QC.tsv"
)
art = root / "reports/manuscript_finemapping_figures_20261224"


def table(f):
    with f.open() as h:
        return list(csv.DictReader(h, delimiter="\t"))


def jsonfile(f):
    return json.loads(f.read_text())


def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def num(x):
    return None if x in ("NA", "", None) else float(x)


def fmt(x):
    if x is None:
        return "NA"
    if isinstance(x, (dict, list)):
        return json.dumps(x, separators=(",", ":"), ensure_ascii=False)
    return x


def seq(x):
    return ";".join(map(str, x)) if x else "–"


def check(a, b, msg):
    if a is None and b is None:
        return
    assert (
        a is not None
        and b is not None
        and math.isclose(float(a), float(b), rel_tol=1e-6, abs_tol=1e-8)
    ), (msg, a, b)


def key(r):
    return tuple(r[k] for k in ("variant_key", "trait", "locus_id", "rsid"))


def unique(rows):
    d = {key(r): r for r in rows}
    assert len(rows) == len(d)
    return d


def write(name, rows, keep=0):
    cols = list(dict.fromkeys(c for row in rows for c in row))
    with (out / name).open("x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([fmt(r.get(k)) for k in cols])


def hashcheck(base, f, remap=None):
    for l in f.read_text().splitlines():
        h, s = l.split("  ", 1)
        if remap and s in remap:
            s = remap[s]
        assert digest(base / s) == h, s


def fasta(chrom, pos, n):
    length, offset, line, tot = fai["chr" + chrom]

    def where(p):
        return offset + (p // line) * tot + p % line

    assert 1 <= pos <= pos + n - 1 <= length
    with fa.open("rb") as f:
        f.seek(where(pos - 1))
        return (
            f.read(where(pos - 1 + n) - where(pos - 1))
            .decode()
            .replace("\n", "")
            .upper()
        )


def norm(c, p, r, b):
    if len(r) == len(b):
        return (p, r, b)
    while r[-1] == b[-1] and p > 1:
        if min(len(r), len(b)) == 1:
            p -= 1
            prev = fasta(c, p, 1)
            r, b = prev + r, prev + b
        r, b = r[:-1], b[:-1]
    while len(r) > 1 and len(b) > 1 and r[0] == b[0]:
        r, b, p = r[1:], b[1:], p + 1
    return p, r, b


fa = root / "data/reference/hg38.fa"
fai = {
    r[0]: tuple(map(int, r[1:]))
    for r in (l.split() for l in Path(str(fa) + ".fai").read_text().splitlines())
}
s1 = next(S.glob("Supplementary_Table_S1*.tsv"))
s2 = next(S.glob("Supplementary_Table_S2*.tsv"))
panel = table(s2)
assert len(unique(panel)) == 44
spine = unique(table(s1))
assert len(spine) == 210
hashcheck(S, S / "SHA256SUMS.txt")
hashcheck(
    R,
    R / "hpc_collection.sha256",
    {"logs/summary.archived.log": "summary.archived.log"},
)
traits = {r["trait"]: r for r in table(gctb_path)}
assert set(traits) == {r["trait"] for r in panel} and len(traits) == 14
rsp = table(R / "collection/all_branches.tsv")
tier = unique(table(R / "tiered_genetic_candidates_v2.tsv"))
frozen = {(r["locus_id"], r["rsid"]): r for r in panel}
tag = {
    ("rs563995", "MCHC"): "Fig3_background",
    ("rs563995", "IRF"): "Fig3c",
    ("rs649540", "IRF"): "Fig3c",
    ("rs187500777", "RC"): "Fig4a",
    ("rs182898363", "RC"): "Fig4a_pair",
    ("rs144204502", "MCV"): "Fig5a",
    ("rs10133795", "MRV"): "Fig5d",
}
out = Path(sys.argv[1])
out.mkdir()
gmeta = {}
for t, tr in traits.items():
    lines = [
        l.split() for l in (a / f"gwfm.{t}.par").read_text().splitlines() if l.strip()
    ]
    par = [dict(zip(lines[0], l)) for l in lines[1:]]
    rflag = [
        v["Parameter"] + "=" + v["GelmanRubin_R"]
        for v in par
        if not math.isfinite(float(v["GelmanRubin_R"]))
        or float(v["GelmanRubin_R"]) > 1.2
    ]
    sdflag = [v["Parameter"] for v in par if not math.isfinite(float(v["SD"]))]
    assert (
        ";".join(rflag) == tr["gctb_global_rhat_flags"]
        and ";".join(sdflag) == tr["gctb_nonfinite_parameter_sd"]
    )
    gmeta[t] = dict(
        trait=t,
        rhat=";".join(rflag) or "none",
        sd=";".join(sdflag) or "none",
        trait_warning=bool(rflag or sdflag),
        source=jsonfile(Q / f"provenance/{t}.submission.json").get("source"),
    )
write("traits.tsv", list(gmeta.values()))
controls = [jsonfile(f) for f in sorted(a.glob("rsp.*.json"))]
control_index = {(r["locus_id"], r["rsid"], r["vare"]): r for r in controls}
partial = "--partial" in sys.argv
if not partial:
    assert len(controls) == len(control_index) == 43
    write("rsp_controls.tsv", controls)
runs = []
regions = []
targets = []
sets = []
peers = []
decisions = {}
paired = []
branches = []
plots = {(r["trait"], r["rsid"]): r for r in table(art / "regional_plot.tsv")}
for i in range(43):
    path = a / f"{i}.result.json"
    if partial and not all(
        (a / f"{i}.{name}.json").exists() for name in ("result", "cond", "native")
    ):
        continue
    d = jsonfile(path)
    ld = d["region"]
    native = jsonfile(a / f"{i}.native.json")
    assert native["locus_id"] == ld["locus"] and native["n_variants"] == ld["n"]
    cond = jsonfile(a / f"{i}.cond.json")
    loc = ld["locus"]
    print(i, loc, flush=True)
    fs = ld["finemap"]
    for fit in fs:
        runs.append(dict(locus_id=loc, **fit))
    config_count = len({fit["config_sha256"] for fit in fs})
    regmax = max(ld[c] for c in ld if c.endswith("max_delta"))
    sd = ld["su_diagnostics"]
    if not sd:
        sd = {"converged": "not_completed_discontinued"}
    record = {k: v for k, v in ld.items() if k not in ("finemap", "su_diagnostics")}
    record.update({"su_" + k: v for k, v in sd.items()})
    record.update(
        n_config_hashes=config_count,
        regional_max_delta=regmax,
        native_max_freq_diff=native["max_af_diff"],
        native_max_target_r_error=max(native["rows"].values()),
    )
    regions.append(record)
    sets += d["sets"]
    peers += d["peers"]
    for x in d["targets"]:
        t = x["rsid"]
        tr = x["trait"]
        c = x["chromosome"]
        pos = int(x["position"])
        row = frozen.get((loc, t))
        case = tag.get((t, tr), "")
        assert row or (tr, t) in [("IRF", "rs563995"), ("RC", "rs182898363")]
        if row:
            cc, pp, pair = row["variant_key"].split(":")
            assert (cc, int(pp)) == (c, pos)
            ref, alt = pair.split(">")
        elif tr == "IRF":
            ref, alt = "G", "A"
        else:
            ref, alt = "A", "C"
        assert {ref, alt} == {x["allele1"], x["allele2"]}
        assert fasta(c, pos, len(ref)) == ref, (t, ref, fasta(c, pos, len(ref)))
        p2, r2, b2 = norm(c, pos, ref, alt)
        assert fasta(c, p2, len(r2)) == r2
        beta = float(x["beta"]) * (1 if x["allele1"] == alt else -1)
        assert x["orientation"] in ("source", "swap")
        result = dict(
            task=i,
            figure=case or "other",
            role="S2" if row else "paired_only",
            rsid=t,
            trait=tr,
            locus_id=loc,
            variant_key=f"{c}:{pos}:{ref}>{alt}",
            fasta_check="match",
            normalized=f"{c}:{p2}:{r2}>{b2}",
            palindromic=ref + alt in ("AT", "TA", "CG", "GC"),
            effect_beta_alt=beta,
            raw_n=ld["n_raw"],
            fitted_n=ld["n"],
            N_median=ld["n_median"],
            native_max_abs_r_error=native["rows"][t],
            regional_max_delta=regmax,
            config_hashes=config_count,
            **cond[t],
        )
        result.update({k: v for k, v in x.items() if not isinstance(v, dict)})
        result["ld_mac_obs"] = round(
            2
            * 24986
            * (1 - x["ld_missing"])
            * min(x["ld_empirical_a1"], 1 - x["ld_empirical_a1"])
        )
        result["max_abs_resid"] = max(map(abs, cond[t].values()))
        pips = [x[b]["pip"] for b in ("base", "repeat", "higher")]
        result.update(
            fm_range=max(pips) - min(pips),
            fm_cross_01=min(pips) < 0.1 <= max(pips),
            fm_cs_flip=len({bool(x[b]["sets"]) for b in ("base", "repeat", "higher")})
            > 1,
            fm_cs_change=any(
                (x[k] is not None and x[k] < 1)
                for k in ("repeat_jaccard", "higher_jaccard")
            ),
            cap10_base=fs[0]["cap"],
            cap10_repeat=fs[1]["cap"],
            cap15=fs[2]["cap"],
            reported_search_convergence=all(fit["converged"] for fit in fs),
            fm_any_warning=any(fit["warnings"] for fit in fs),
        )
        for b in (
            "base",
            "repeat",
            "higher",
            "su",
            "adaptive",
            "fixed_0.001",
            "fixed_0.01",
        ):
            rec = x.get(b)
            if rec is None:
                continue
            for k in (
                "pip",
                "score",
                "K",
                "vare",
                "converged",
                "sizes",
                "lead",
                "min_r",
            ):
                if k in rec:
                    result[b + "_" + k] = (
                        seq(rec[k]) if isinstance(rec[k], list) else rec[k]
                    )
            result[b + "_member"] = bool(rec["sets"])
        result["su_fit"] = sd["converged"]
        result["su_limit"] = sd.get("causal_limit_review")
        result["su_boundary"] = sd.get("boundary_review")
        result["rsp_first_converged"] = ld["rsparse_history"]["adaptive"][0][
            "converged"
        ]
        if case and tr != "MCHC":
            plot = plots[tr, t]
            for k, b in [("finemap_pip", "base"), ("susie_pip", "su")]:
                check(plot[k], x[b]["pip"], (tr, t, k))
        if row:
            k = key(row)
            origin = spine[k]
            for f in (
                "FINEMAP_pip",
                "SuSiE_pip",
                "gctb_pip_separate",
                "scientific_qc",
                "regional_qc",
                "rsp_status",
                "genetic_priority_tier_v2",
            ):
                assert row[f] == origin[f], (t, f, row[f], origin[f])
            check(beta, num(row["selected_gwas_beta_alt"]), t)
            check(pips[0], num(row["FINEMAP_pip"]), t)
            check(result.get("su_pip"), num(row["SuSiE_pip"]), t)
            for b, col in [
                ("base", "FINEMAP_target_cs_sizes"),
                ("su", "SuSiE_target_cs_sizes"),
            ]:
                val = (
                    []
                    if row[col] in ("", "NA")
                    else sorted(map(lambda s: int(float(s)), row[col].split(";")))
                )
                assert val == sorted(x.get(b, {}).get("sizes", [])), (t, b, val)
            assert (
                tier[k]["genetic_priority_tier_v2"] == row["genetic_priority_tier_v2"]
            )
            assert (
                row["gctb_global_rhat_flags"] == gmeta[tr]["rhat"]
                and row["gctb_nonfinite_parameter_sd"] == gmeta[tr]["sd"]
            )
            gv = [
                r
                for r in table(a / f"gwfm.{tr}.tsv")
                if r["Chrom"] == c
                and int(r["Position"]) == pos
                and {r["A1"], r["A2"]} == {ref, alt}
            ]
            assert len(gv) <= 1
            check(num(row["gctb_pip_separate"]), num(gv[0]["PIP"]) if gv else None, t)
            result.update(
                gctb_global=row["gctb_trait_qc_flag"],
                gctb_rechecked=num(gv[0]["PIP"]) if gv else None,
                gctb_snp_name=gv[0]["Name"] if gv else None,
                gctb_snp_rhat=num(gv[0]["GelmanRubin_R"]) if gv else None,
                gctb_skeptical=gv[0]["Name"]
                in (a / f"gwfm.{tr}.skeptical").read_text().split()
                if gv and (a / f"gwfm.{tr}.skeptical").exists()
                else None,
            )
            for b, col in [
                ("adaptive", "score"),
                ("fixed_0.001", "f001_score"),
                ("fixed_0.01", "f01_score"),
            ]:
                check(num(row[col]), result.get(b + "_score"), (t, b))
                z = [u for u in rsp if key(u) == k and u["branch"] == b]
                assert len(z) == int(b in x)
                if z:
                    assert (z[0]["member"] == "True") == result[b + "_member"]
            result["tier"] = row["genetic_priority_tier_v2"].split("_")[0]
            result["rsp_historical"] = row["rsp_status"]
        else:
            result["tier"] = "comparison"
        for b in ("adaptive", "fixed_0.001", "fixed_0.01", "zero_control"):
            v = {"fixed_0.001": 0.001, "fixed_0.01": 0.01, "zero_control": 0}.get(b)
            newer = control_index.get((loc, t, v))
            if newer:
                assert b not in x and newer["ld_sha256"] == ld["ld_sha256"]
                result[b + "_member"] = newer["raw_member"]
                result[b + "_converged"] = newer["converged"]
                result[b + "_score"] = newer["score"]
                result[b + "_sizes"] = newer["group_size"]
                result[b + "_lead"] = seq(newer["lead"])
                result[b + "_K"] = 10
                result[b + "_vare"] = v
            if b in x or newer:
                branches.append(
                    dict(
                        locus_id=loc,
                        trait=tr,
                        rsid=t,
                        role=result["role"],
                        branch=b,
                        source="new_control" if newer else "archive",
                        **{
                            f: result[b + "_" + f]
                            for f in (
                                "converged",
                                "K",
                                "vare",
                                "score",
                                "member",
                                "sizes",
                                "lead",
                            )
                        },
                    )
                )
        targets.append(result)
        if case:
            paired.append(result)
        if row:
            decisions[key(row)] = result
if not partial:
    assert (
        len(targets) == 46
        and len(decisions) == 44
        and len(regions) == 43
        and len(paired) == 7
    )
if targets:
    write("regions.tsv", regions)
    write("finemap_runs.tsv", runs)
    write("target_cs_by_k.tsv", sets)
    write("members_proxies.tsv", peers)
    write("target_diagnostics.tsv", targets)
    write("figure_cases.tsv", paired)
    write("rsparse_branches.tsv", branches)
    write(
        "overlay_44.tsv",
        [
            dict(
                r,
                **{
                    "audit_" + c: v
                    for c, v in decisions[key(r)].items()
                    if c not in ("trait", "variant_key", "rsid", "locus_id")
                },
            )
            for r in panel
            if key(r) in decisions
        ],
    )
print("assembled", len(regions), len(decisions), len(peers))
