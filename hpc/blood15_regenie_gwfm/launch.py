"""Complete the 57-trait REGENIE GWFM inventory using the corrected erythroid workflow."""
import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

base = Path("/__vartfbridge__/work")
old = base / "erythroid14_regenie_gwfm_hg38_20260915"
bio = base / "biochemical_28_gwfm_hg38_20260902"
panel = Path(__file__).resolve().parent
meta = panel / "run_metadata"
workflow = panel / "workflow"
source_root = base / "varTFBridge/blood29_regenie_additional15_source_20261113"
codes = set("WBC Neutrophill NP Lymphocyte LP Monocyte MP Eosinophill EP Basophill BP Platelet_count MPV PDW Platelet_crit".split())
slurm = Path("/__vartfbridge__/slurm")


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def table(path, records):
    tmp = path.with_suffix(".tmp")
    with tmp.open("w") as stream:
        w = csv.DictWriter(stream, records[0].keys(), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)
    tmp.replace(path)


def nonempty(path):
    return path.is_file() and path.stat().st_size > 0


def inventory():
    entries = []
    for row in read(bio / "run_metadata/traits_28.tsv"):
        code = row["trait"]
        entries.append(("biochemical", code, bio, bio / "results" / code,
                        bio / "status" / (code + ".complete"), None))
    for path in sorted((old / "traits").iterdir()):
        code = path.name
        entries.append(("erythroid", code, path, path / "results" / (code + "_hg38"),
                        path / "status/hg38.complete", path / f"results/{code}_hg38.forward.snpRes.gz"))
    for code in sorted(codes):
        path = panel / "traits" / code
        entries.append(("additional_blood", code, path, path / "results" / (code + "_hg38"),
                        path / "status/hg38.complete", path / f"results/{code}_hg38.forward.snpRes.gz"))
    rows = []
    for cohort, code, path, prefix, marker, forward in entries:
        files = [Path(str(prefix) + "." + ext) for ext in ("snpRes","parRes","lcs","lcsRes")]
        ready = all(nonempty(p) for p in files) and marker.is_file()
        export = forward is None or nonempty(forward)
        rows.append(dict(cohort=cohort, trait=code, root=str(path), results_prefix=str(prefix),
                         fit_outputs_present=int(ready), usable_export_or_original=int(ready and export),
                         new_postfit_qc_record=int(nonempty(path / "qc/postfit.json")) if cohort=="additional_blood" else "NA",
                         scientific_review="retain_original_QC"))
    if len(rows) != 57 or sum(r["cohort"]=="biochemical" for r in rows)!=28:
        raise ValueError("Unexpected panel membership")
    table(meta / "panel57.tsv", rows)
    return rows


def stage_workflow():
    sources = read(base / "varTFBridge/blood15_regenie_unified_ld_20261113/sources.tsv")
    verified = {r["source_file"]: r for r in read(source_root / "verified_transfer_manifest.tsv")}
    if len(sources)!=15 or {r["trait"] for r in sources}!=codes:
        raise ValueError("Unexpected blood GWAS panel")
    for d in ("source","log","traits","workflow"):
        (panel / d).mkdir(exist_ok=False)
    manifest = []
    for r in sources:
        code, path = r["trait"], Path(r["hpc_path"])
        if any(r[k]!=v for k,v in verified[r["source_file"]].items()) or path.stat().st_size!=int(r["gzip_bytes"]):
            raise ValueError(f"Source differs from transfer receipt for {code}")
        with gzip.open(path,"rt") as stream:
            hdr = stream.readline().strip().split("\t")
            if not set("CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE p_regenie LOG10P".split()).issubset(hdr):
                raise ValueError(f"Incompatible GWAS header for {code}")
        (panel / "source" / path.name).symlink_to(path)
        (panel / "traits" / code).mkdir()
        manifest.append(dict(trait=code,label=code,source=path.name,sha256=r["gzip_sha256"],bytes=r["gzip_bytes"]))
    shutil.copy2(source_root / "verified_transfer_manifest.tsv", meta)
    table(workflow / "traits.tsv", manifest)
    (panel / "source/hg19ToHg38.over.chain.gz").symlink_to((old / "source/hg19ToHg38.over.chain.gz").resolve(strict=True))
    for name in ("postfit.py","post_imputation_qc.py","investigate_strand.py","export_hg38_forward.py",
                 "harmonization.py","monitor_exec.py","openmp_probe.c","wait_source.py","stage.sh","prepare.py"):
        shutil.copy2(old / "workflow" / name, workflow / name)
    # Accept the two original source codes containing an underscore and mixed case.
    for name, pattern, new, expected in [
        ("stage.sh","^[A-Z0-9]+$","^[A-Za-z0-9_]+$","da404be308225c6ee8c1a05f99eb610ca02740290dc3ece4fc1b97fb74a6209f"),
        ("prepare.py","not trait.isalnum()","not trait.replace('_', '').isalnum()","357d047fa94a7a972f84bd34817164d3b9a4555527a6f3c8dc4f8f02d475512e")]:
        p = workflow / name
        if hashlib.sha256(p.read_bytes()).hexdigest()!=expected or p.read_text().count(pattern)!=1:
            raise ValueError(f"Unreviewed workflow change: {p}")
        p.write_text(p.read_text().replace(pattern,new))
    subprocess.run(["bash","-n",str(workflow/"stage.sh")],check=True)
    hashes = [hashlib.sha256(p.read_bytes()).hexdigest()+"  "+str(p) for p in sorted(workflow.iterdir())]
    (meta/"workflow.sha256").write_text("\n".join(hashes)+"\n")


def launch():
    meta.mkdir(exist_ok=False)
    rows = inventory()
    if not all(r["usable_export_or_original"] for r in rows if r["cohort"]!="additional_blood"):
        raise ValueError("An existing panel output needs reconciliation")
    stage_workflow()
    running = subprocess.check_output([str(slurm/"squeue"),"-r","-h","--me","-t","RUNNING,COMPLETING,CONFIGURING","-o","%i"],text=True).splitlines()
    if len(running)+21>190:
        raise RuntimeError("Insufficient running-job headroom for the planned arrays")
    stages = [
        ("prepare","cpu1,cpu2",4,"96G","06:00:00"),("impute","fat,sugon",8,"800G","2-00:00:00"),
        ("qc","cpu1,cpu2",2,"16G","04:00:00"),("fit","sugon",64,"800G","7-00:00:00"),
        ("export","cpu1,cpu2",2,"24G","06:00:00"),("collect","cpu1,cpu2",1,"1G","00:20:00")]
    jobs = []
    for stage, part, cpus, mem, wall in stages:
        cmd = [str(slurm/"sbatch"),"--parsable",f"--partition={part}",f"--cpus-per-task={cpus}",f"--mem={mem}",f"--time={wall}",
               f"--chdir={panel}",f"--job-name=gw15_{stage}",f"--output={panel}/log/{stage}.%A_%a.out"]
        if stage!="collect":
            cmd += ["--array=1-15%4","--ntasks=1","--nodes=1"]
        if stage=="fit":
            cmd += ["--exclusive"]
        dep = jobs[-1]["job_id"] if jobs else ""
        if not dep:
            cmd.append("--hold")
        elif stage=="collect":
            cmd.append(f"--dependency=afterany:{dep}")
        else:
            cmd.extend([f"--dependency=aftercorr:{dep}","--kill-on-invalid-dep=yes"])
        if stage=="collect":
            cmd += ["--wrap",f"{sys.executable} {panel}/launch.py collect"]
        else:
            cmd += [str(workflow/"stage.sh"),str(panel),stage]
        jid = subprocess.check_output(cmd,text=True).strip().split(";")[0]
        if not jid.isdigit():
            raise RuntimeError("Ambiguous submission receipt: "+jid)
        jobs.append(dict(stage=stage,job_id=jid,predecessor=dep,submitted_utc=datetime.now(timezone.utc).isoformat(),command=" ".join(cmd)))
        table(meta/"jobs.tsv",jobs)
    subprocess.run([str(slurm/"scontrol"),"release",jobs[0]["job_id"]],check=True)
    print([(r["stage"],r["job_id"]) for r in jobs])


if __name__=="__main__":
    if len(sys.argv)==2 and sys.argv[1]=="collect":
        observed=inventory()
        print(f"Exports/original outputs present for {sum(r['usable_export_or_original'] for r in observed)}/57")
        sys.exit(0 if all(r["usable_export_or_original"] and r["new_postfit_qc_record"]!=0 for r in observed) else 1)
    launch()
