"""Compare K562 ChIP support for covariate-matched occurrences of each motif."""
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
from pyfaidx import Fasta
from scipy.spatial import cKDTree
from scipy.stats import t

BASE = Path("/__vartfbridge__/shared")
PROJECT = Path("/__vartfbridge__/work/varTFBridge")
FOOTPRINT = PROJECT / "foodie_three_cell_20261020/input/K562_NDR_Called_Footprints.bed"
PEAKS = PROJECT / "foodie_motif_perturbation_pilot_20261021/resources/input"
SIGNALS = PROJECT / "mch_dnase_exchangeability_20261102/resources"
FIMO = BASE / "TFBS_calling_benchmarking/FIMO_result/jaspar2026_1e-4_new"
FASTA = BASE / "databases/golden_path_hg38/hg38.fa"
GTF = BASE / "databases/gencode/v49_hg38/gencode.v49.annotation.gtf"
CHROMS = [f"chr{i}" for i in range(1, 23)]
COMPLEMENT = str.maketrans("ACGT", "TGCA")
COVARIATES = ["log_dnase", "gc101", "log_tss"]
BALANCE = ["score", *COVARIATES, "log_dnase_r1", "log_dnase_r2"]
CALIPERS = np.array([0.5, 0.08, 0.5])
STRICT_DNASE_CALIPER = 0.08


def read_bed(path, summit=False):
    intervals = defaultdict(list)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        for line in handle:
            fields = line.split()
            if not fields or fields[0] not in CHROMS:
                continue
            chrom, start, end = fields[:3]
            start, end = int(start), int(end)
            if summit:
                offset = int(fields[9])
                if not 0 <= offset < end - start:
                    continue
                center = start + offset
                start, end = max(start, center - 100), min(end, center + 101)
            intervals[chrom].append((start, end))
    return intervals


def index_bed(intervals, merge=False):
    index = {}
    for chrom in CHROMS:
        sorted_regions = sorted(intervals[chrom])
        regions = []
        for start, end in sorted_regions:
            if merge and regions and start < regions[-1][1]:
                regions[-1] = (regions[-1][0], max(end, regions[-1][1]))
            else:
                regions.append((start, end))
        starts = np.asarray([r[0] for r in regions], dtype=int)
        ends = np.asarray([r[1] for r in regions], dtype=int)
        index[chrom] = starts, np.maximum.accumulate(ends)
    return index


def overlaps(index, start, end):
    starts, ends = index
    last = np.searchsorted(starts, end, side="left") - 1
    return last >= 0 and ends[last] > start


def contains(index, start, end):
    starts, ends = index
    last = np.searchsorted(starts, start, side="right") - 1
    return last >= 0 and ends[last] >= end


def load_tss(path):
    sites = defaultdict(set)
    with path.open() as handle:
        for line in handle:
            fields = line.split("\t", 8)
            if fields[0] not in CHROMS or fields[2] != "transcript":
                continue
            if 'transcript_type "protein_coding";' in fields[8]:
                position = int(fields[3 if fields[6] == "+" else 4]) - 1
                sites[fields[0]].add(position)
    return {chrom: np.asarray(sorted(sites[chrom]), dtype=int) for chrom in CHROMS}


def read_motifs(path, profile, dnase, footprint):
    counts = defaultdict(int)
    rows = set()
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 10 or fields[2] not in CHROMS:
                continue
            if fields[0] != profile:
                raise ValueError(f"Unexpected profile in {path}: {fields[0]}")
            _, _, chrom, start, end, strand, score, _, _, sequence = fields
            counts["autosomal_scan_rows"] += 1
            start, end = int(start) - 1, int(end)
            if not contains(dnase[chrom], start, end):
                continue
            counts["accessible_scan_rows"] += 1
            exposed = contains(footprint[chrom], start, end)
            if not exposed and overlaps(footprint[chrom], start, end):
                counts["partial_overlap_excluded"] += 1
                continue
            rows.add((chrom, start, end, strand, float(score), sequence.upper(), exposed))
    counts["unique_accessible_eligible"] = len(rows)
    return sorted(rows), counts


def annotate(rows, reference, signals, tss, replicates, counts):
    annotated = []
    cache = {}
    for chrom, start, end, strand, score, sequence, exposed in rows:
        observed = str(reference[chrom][start:end]).upper()
        if strand == "-":
            observed = observed.translate(COMPLEMENT)[::-1]
        if sequence != observed:
            counts["reference_mismatches"] += 1
            continue
        center = (start + end - 1) // 2
        key = chrom, center
        if key not in cache:
            cache[key] = covariates(chrom, center, reference, signals, tss)
        values = cache[key]
        if values is None:
            counts["incomplete_covariates"] += 1
            continue
        both = all(contains(replicate[chrom], start, end) for replicate in replicates)
        annotated.append((chrom, start, end, strand, score, exposed, both, *values))
    columns = [
        "chrom", "start", "end", "strand", "score", "exposed", "both_dnase",
        *COVARIATES, "log_dnase_r1", "log_dnase_r2", "promoter",
    ]
    return pd.DataFrame(annotated, columns=columns)


def covariates(chrom, center, reference, signals, tss):
    if center < 250 or center + 251 > len(reference[chrom]):
        return None
    sequence = str(reference[chrom][center - 50:center + 51]).upper()
    if set(sequence) - set("ACGT"):
        return None
    dnase = []
    for signal in signals:
        start, end = center - 250, center + 251
        value = signal.stats(chrom, start, end, exact=True)[0]
        if value is None or not np.isfinite(value) or value < 0:
            return None
        dnase.append(value)
    sites = tss[chrom]
    idx = sites.searchsorted(center)
    lo, hi = max(0, idx - 1), min(len(sites), idx + 1)
    distance = np.min(np.abs(sites[lo:hi] - center))
    gc = (sequence.count("G") + sequence.count("C")) / 101
    return np.log1p(np.mean(dnase)), gc, np.log10(1 + distance), *np.log1p(dnase), distance <= 1000


def match(frame, strict):
    variables = COVARIATES
    limits = CALIPERS
    if strict:
        variables = [*variables, "log_dnase_r1", "log_dnase_r2"]
        limits = np.array([STRICT_DNASE_CALIPER, *CALIPERS[1:], STRICT_DNASE_CALIPER, STRICT_DNASE_CALIPER])
    pairs = []
    for _, strata in frame.groupby(["chrom", "score", "promoter"], sort=False):
        cases = strata[strata.exposed]
        controls = strata[~strata.exposed]
        if cases.empty or controls.empty:
            continue
        case_values = cases[variables].to_numpy() / limits
        control_values = controls[variables].to_numpy() / limits
        candidates = cKDTree(control_values).query_ball_point(case_values, 1.0, p=np.inf)
        case_ids, control_ids = cases.index.to_numpy(), controls.index.to_numpy()
        used = set()
        for i in sorted(range(len(cases)), key=lambda idx: (len(candidates[idx]), idx)):
            available = sorted(set(candidates[i]) - used)
            if available:
                nearest = np.argmin(np.linalg.norm(control_values[available] - case_values[i], axis=1))
                j = available[nearest]
                pairs.append((case_ids[i], control_ids[j]))
                used.add(j)
    return pd.DataFrame(pairs, columns=["footprint_index", "control_index"])


def smd(a, b):
    if len(a) < 2 or len(b) < 2:
        return np.nan
    pooled = np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
    return (a.mean() - b.mean()) / pooled if pooled else (0 if a.mean() == b.mean() else np.inf)


def chip_support(frame, indexes):
    return np.array([
        overlaps(indexes[row.chrom], (row.start + row.end - 1) // 2, (row.start + row.end - 1) // 2 + 1)
        for row in frame.itertuples(index=False)
    ], dtype=bool)


def evaluate(label, cases, controls, peak_file, summit):
    index = index_bed(read_bed(peak_file, summit=summit))
    occupied_cases = chip_support(cases, index)
    occupied_controls = chip_support(controls, index)
    differences = occupied_cases.astype(int) - occupied_controls
    effect = differences.mean() if len(differences) else np.nan
    by_chrom = pd.DataFrame({"chrom": cases.chrom.to_numpy(), "difference": differences}).groupby("chrom").difference.agg(["sum", "size"])
    k = len(by_chrom)
    lower = upper = np.nan
    if k > 1:
        drop_one = (differences.sum() - by_chrom["sum"]) / (len(differences) - by_chrom["size"])
        se = np.sqrt((k - 1) / k * np.square(drop_one - drop_one.mean()).sum())
        margin = t.ppf(0.975, k - 1) * se
        lower, upper = max(-1, effect - margin), min(1, effect + margin)
    result = {
        "endpoint": label, "accession": peak_file.name.split(".")[0],
        "pairs": len(differences), "chromosomes": k,
        "footprint_bound": occupied_cases.sum(), "control_bound": occupied_controls.sum(),
        "fp_only_bound": int((differences == 1).sum()), "control_only_bound": int((differences == -1).sum()),
        "delta": effect, "ci95_low": lower, "ci95_high": upper,
    }
    return result, occupied_cases, occupied_controls


def run(work, tf, strict):
    config = json.loads((work / "panel.json").read_text())[tf]
    profile = config["profile"]
    output = work / "results" / tf
    output.mkdir(parents=True, exist_ok=False)
    fimo_path = FIMO / tf / profile / "fimo.tsv"
    peak_paths = [PEAKS / f"{accession}.bed.gz" for accession in ("ENCFF821KDJ", "ENCFF433TIR")]
    signal_paths = [SIGNALS / f"{accession}.bigWig" for accession in ("ENCFF413AHU", "ENCFF936BDN")]
    peak_sets = [read_bed(path) for path in peak_paths]
    union = index_bed({chrom: peak_sets[0][chrom] + peak_sets[1][chrom] for chrom in CHROMS}, merge=True)
    footprint = index_bed(read_bed(FOOTPRINT))
    rows, counts = read_motifs(fimo_path, profile, union, footprint)
    reference = Fasta(str(FASTA), rebuild=False)
    signals = [pyBigWig.open(str(path)) for path in signal_paths]
    frame = annotate(rows, reference, signals, load_tss(GTF), [index_bed(peaks, merge=True) for peaks in peak_sets], counts)
    for signal in signals:
        signal.close()
    reference.close()
    if counts["reference_mismatches"]:
        raise ValueError(f"{tf}: {counts['reference_mismatches']} motif sequences disagree with hg38")
    peak_files = {}
    for role in ("primary", "alternate"):
        if role in config:
            info = config[role]
            path = work / "peaks" / f"{info['file_accession']}.bed.gz"
            if hashlib.md5(path.read_bytes()).hexdigest() != info["md5sum"]:
                raise ValueError(f"ENCODE checksum mismatch: {path}")
            peak_files[role] = path
    summaries, balances, audits = [], [], []
    for scope in ("union", "both_replicates"):
        universe = frame if scope == "union" else frame[frame.both_dnase]
        pairs = match(universe, strict)
        cases, controls = frame.loc[pairs.footprint_index], frame.loc[pairs.control_index]
        pool_a, pool_b = universe[universe.exposed], universe[~universe.exposed]
        audit = {"tf": tf, "profile": profile, "scope": scope, "eligible_fp": len(pool_a), "eligible_controls": len(pool_b), "pairs": len(pairs)}
        audits.append(audit)
        for variable in BALANCE:
            balances.append({
                "tf": tf, "profile": profile, "scope": scope, "variable": variable,
                "smd_before": smd(pool_a[variable], pool_b[variable]),
                "smd_after": smd(cases[variable], controls[variable]),
            })
        pairs = pd.concat([
            cases.reset_index(drop=True).add_prefix("fp_"),
            controls.reset_index(drop=True).add_prefix("control_"),
        ], axis=1)
        for role, peak_path in peak_files.items():
            for summit in (False, True):
                endpoint = f"{role}_{'summit100' if summit else 'peak'}"
                summary, a, b = evaluate(endpoint, cases, controls, peak_path, summit)
                summaries.append({**audit, **summary})
                pairs[f"fp_{endpoint}"] = a
                pairs[f"control_{endpoint}"] = b
        pairs.to_csv(output / f"pairs_{scope}.tsv.gz", sep="\t", index=False)
        print(tf, audit, flush=True)
    for name, records in (("summary", summaries), ("balance", balances), ("audit", audits)):
        pd.DataFrame(records).to_csv(output / f"{name}.tsv", sep="\t", index=False)
    (output / "input_counts.json").write_text(json.dumps(dict(counts), indent=2) + "\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2], strict="--strict" in sys.argv[3:])
