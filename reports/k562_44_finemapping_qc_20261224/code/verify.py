import json, csv, hashlib, subprocess, re, sys, collections
from pathlib import Path
from html.parser import HTMLParser

q = Path(__file__).resolve().parents[1]
r = q / "results"
p = q / "provenance"
repo = q.parents[1]
ms = repo / "manuscript/foodie_integrative_analysis_20261123"
S = ms / "supplementary_tables"
remote = "/__vartfbridge__/work/varTFBridge/" + q.name


def h(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def tab(f):
    return list(csv.DictReader(open(f), delimiter="\t"))


def manifest(f):
    for v in f.read_text().splitlines():
        sha, name = v.split("  ", 1)
        assert h(q / name) == sha, name


for f in ("cluster_code.sha256", "collection.sha256"):
    manifest(p / f)
for d in (S, ms / "k562_figures/evo2_palette_v1"):
    subprocess.run(
        ["shasum", "-a", "256", "-c", "SHA256SUMS.txt"],
        cwd=d,
        check=True,
        stdout=subprocess.DEVNULL,
    )
# Load the original job IDs in submission order from private provenance.
# Each key identifies an ordered task group, including both collection waves.
job_ids = json.loads((p / "job_ids.json").read_text())
groups = ("search", "ldcheck", "conditional", "collect_first", "collect_second",
          "gctb", "gwfm", "rsp", "native", "test_core", "source", "config")
assert set(job_ids) == set(groups)
assert len(set(job_ids.values())) == len(groups)
assert all(isinstance(value, str) and value.isdecimal() for value in job_ids.values())
expected = {
    job_ids[groups[0]]: (86, "0-85%32", "search.sh"),
    job_ids[groups[1]]: (43, "0-42%14", "check.sh ldcheck"),
    job_ids[groups[2]]: (43, "0-42%16", "conditional.sh"),
    job_ids[groups[3]]: (3, "11-13", "check.sh collect"),
    job_ids[groups[4]]: (41, "0-11,14-42%12", "check.sh collect"),
    job_ids[groups[5]]: (14, "0-13%7", "gctb.sh"),
    job_ids[groups[6]]: (14, "0-13%7", "gwfm.sh"),
    job_ids[groups[7]]: (43, "0-42%24", "rsp.sh"),
    job_ids[groups[8]]: (43, "0-42%10", "check.sh native"),
    job_ids[groups[9]]: (5, "5,17,26,40,41", "check.sh test_core"),
    job_ids[groups[10]]: (43, "0-42%12", "check.sh source"),
    job_ids[groups[11]]: (43, "0-42%12", "check.sh config"),
}
jobs = list(csv.DictReader(open(p / "sacct.psv"), delimiter="|"))
observed = (p / "observed.txt").read_text().strip()
assert (
    len(jobs)
    == len(set(x["JobID"] for x in jobs))
    == sum(v[0] for v in expected.values())
)
with (q / "jobs.tsv").open("x") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(
        "job_id tasks completed failure_count first_start last_end checked_at run_directory submission_parameters".split()
    )
    for jid, (n, array, script) in expected.items():
        tasks = [x for x in jobs if x["JobID"].split("_")[0] == jid]
        assert len(tasks) == n
        ok = sum(x["State"] == "COMPLETED" and x["ExitCode"] == "0:0" for x in tasks)
        assert ok == (0 if jid == job_ids[groups[5]] else n)
        a = tasks[0]
        dep = (
            " --dependency=afterany:" + job_ids["search"] + ":" + job_ids["ldcheck"]
            if jid == job_ids[groups[4]]
            else " --dependency=afterany:" + job_ids["search"]
            if jid == job_ids[groups[11]]
            else ""
        )
        w.writerow(
            [
                jid,
                n,
                ok,
                n - ok,
                min(x["Start"] for x in tasks),
                max(x["End"] for x in tasks),
                observed,
                remote,
                f"sbatch -J {a['JobName']} -p {a['Partition']} --array={array} -c{a['AllocCPUS']} --mem={a['ReqMem']} -t {a['Timelimit']}{dep} code/{script}",
            ]
        )
a = tab(r / "audited_S2.tsv")
f = tab(next(S.glob("Supplementary_Table_S2*tsv")))
assert (
    len(a) == len(f) == 44
    and len(f[0]) == 102
    and all(all(x[k] == u for k, u in row.items()) for row, x in zip(f, a))
)
assert all(
    x["audit_fasta_check"] == "match" and x["audit_normalized"] == x["variant_key"]
    for x in a
)
assert sum(float(x["audit_fm_range_without_invalid_config"]) >= 0.1 for x in a) == 2
assert sum(x["audit_cs_flip_without_invalid_config"] == "True" for x in a) == 2
assert (
    len(
        set(
            x["locus_id"]
            for x in a
            if float(x["audit_regional_delta_without_invalid_config"]) >= 0.1
        )
    )
    == 7
)
assert all(x["audit_reported_search_convergence"] == "True" for x in a)
assert len({x["fp_id"] for x in a}) == 42
for name, n in [
    ("finemap_runs", 129),
    ("regions", 43),
    ("figure_cases", 7),
    ("target_diagnostics", 46),
    ("review_44", 44),
    ("rsp_controls", 43),
    ("configurations", 129),
    ("members_proxies", 1172),
    ("source_trace", 46),
]:
    assert len(tab(r / (name + ".tsv"))) == n
for name, n in [
    ("adaptive", 30),
    ("fixed_0.001", 43),
    ("fixed_0.01", 42),
    ("zero_control", 14),
]:
    arr = [
        x
        for x in tab(r / "rsparse_branches.tsv")
        if x["branch"] == name and x["role"] == "S2"
    ]
    assert len(arr) == (15 if name == "zero_control" else 44) and all(
        x["converged"] == "True" for x in arr
    )
    assert sum(x["member"] == "True" for x in arr) == n
assert all(h(u) == h(q / "small" / u.name) for u in (q / "pilot").glob("*.json"))
assert not (p / "active.txt").read_text().strip()
t = (r / "index.html").read_text()
assert t.count("<details ") == 44 and t.count("</details>") == 44
subprocess.run(
    ["node", "--check", "-"],
    input=t.split("<script>")[1].split("</script>")[0],
    text=True,
    check=True,
)
for f in [
    ms / "results_5_en.md",
    ms / "k562_figures/evo2_palette_v1/figure_legends_all_en.md",
    ms / "manuscript_full_en.md",
    ms / "results_with_figures_en.html",
]:
    assert (
        "failed to converge" not in f.read_text()
        or "K* = 10 failed to converge" not in f.read_text()
    )
receipt = dict(
    observed_at=observed,
    remote=remote,
    project=str(repo),
    terminal_jobs=len(jobs),
    initial_wrong_path_failures=14,
    corrected_gwfm=14,
    active=0,
    verified_hpc_files=len((p / "collection.sha256").read_text().splitlines()),
    n_individual_records=len(a),
    n_extra_comparators=2,
    old_columns_preserved=102,
    shasum_frozen_tables="6/6",
    total_trait_regions=43,
    signed_ld_rows=46,
    original_fm=43,
    new_fm=86,
    one_numerically_unusable="rs28605390 IRF kmax=15",
    additional_rsp=43,
    archived_susie_missing=7,
    gctb_snp_records=42,
    scientific_scope="per-record diagnostics, no automatic tier promotion or regional certification",
)
(q / "collection_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
for f in [q / "README.md", r / "review_zh.md", r / "index.html"]:
    for url in re.findall(r'\]\(([^)]+)\)|href="([^"]+)"', f.read_text()):
        link = next(x for x in url if x)
        assert (f.parent / link).exists(), link
inputs = [
    *S.glob("*.tsv"),
    S / "SHA256SUMS.txt",
    repo / "reports/k562_210_rsparsepro_20261125/collection/all_branches.tsv",
    repo / "reports/k562_210_rsparsepro_20261125/tiered_genetic_candidates_v2.tsv",
    repo / "reports/manuscript_finemapping_figures_20261224/regional_plot.tsv",
    repo / "reports/rs144204502_mac_sensitivity_20261103/final_collection_summary.json",
    repo
    / "manuscript/foodie_integrative_analysis_20261110/figures_2_3/Figure_3_region_QC.tsv",
    repo / "data/reference/hg38.fa.fai",
]
(q / "local_sources.sha256").write_text(
    "".join(f"{h(f)}  {f.relative_to(repo)}\n" for f in inputs)
)
print(json.dumps(receipt, indent=2))
