"""Validate and compare matched footprint/NDR S-LDSC results."""
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

from prepare import METRICS, load, log_for, validated_result, write


def numeric(value):
    try:
        val = float(value)
        return val if math.isfinite(val) else None
    except (TypeError, ValueError):
        return None


def log_value(log, key):
    hits = re.findall(rf"{key}\s*:\s*([^\s(]+)", log, re.IGNORECASE)
    return numeric(hits[-1]) if hits else None


def describe(task, path):
    row = next(x for x in load(path) if x["Category"] == task["stem"] + "L2_0")
    log = log_for(path).read_text(errors="replace")
    metrics = {m: numeric(row[m]) for m in METRICS}
    h2 = log_value(log, r"Total Observed scale h2")
    chi2 = log_value(log, r"Mean Chi\^2")
    intercept = log_value(log, r"Intercept")
    flags = []
    if any(v is None for v in metrics.values()):
        flags.append("nonfinite_annotation_metric")
    if "ill-conditioned" in log.lower():
        flags.append("ill_conditioned_ld_score_matrix")
    if h2 is None:
        flags.append("total_h2_missing")
    elif h2 <= 0:
        flags.append("total_h2_nonpositive")
    if chi2 is not None and chi2 <= 1.02:
        flags.append("mean_chi2_le_1.02")
    return {
        **task, **metrics, "total_h2": h2, "mean_chi2": chi2, "intercept": intercept,
        "qc_flags": ";".join(flags), "regression_log": str(log_for(path)), "result_path": str(path),
        "result_source": "reused" if task["prior_result"] else "new",
    }


def bh(rows):
    ranked = sorted((r for r in rows if r["Enrichment_p"] is not None), key=lambda r: r["Enrichment_p"])
    last = 1.0
    for rank, row in reversed(list(enumerate(ranked, start=1))):
        last = min(last, row["Enrichment_p"] * len(ranked) / rank)
        row["Enrichment_q_within_panel"] = last
    for row in rows:
        row.setdefault("Enrichment_q_within_panel", None)


def diff(a, b):
    return a-b if a is not None and b is not None else None


def collect(work, output):
    output.mkdir()
    rows, missing = [], []
    for t in load(work / "tasks_all.tsv"):
        path = Path(t["prior_result"] or t["expected_result"])
        if not validated_result(path, t):
            missing.append({**t, "reason": "missing_or_provenance_QC_failed"})
        else:
            rows.append(describe(t, path))
    by_panel, paired = defaultdict(list), defaultdict(dict)
    for row in rows:
        by_panel[row["panel"]].append(row)
        key = (row["panel"], row["trait"], row["cell"], row["cell_slug"])
        assert row["annotation"] not in paired[key]
        paired[key][row["annotation"]] = row
    for group in by_panel.values():
        expected = 1218 if group[0]["panel"] == "blood29" else 1176
        if len(group) == expected:
            bh(group)
        else:
            for row in group:
                row["Enrichment_q_within_panel"] = None
    comparisons = []
    for key, group in sorted(paired.items()):
        if set(group) != {"FPraw", "NDRraw"}:
            continue
        fp, ndr = (group[a] for a in ("FPraw", "NDRraw"))
        record = dict(zip(("panel", "trait", "cell", "cell_slug"), key))
        for name in ("Enrichment", "Enrichment_std_error", "Enrichment_p", "Enrichment_q_within_panel", "Prop._h2", "Prop._SNPs", "qc_flags"):
            record[f"FPraw_{name}"] = fp[name]
            record[f"NDRraw_{name}"] = ndr[name]
        record["enrichment_difference_FP_minus_NDR"] = diff(fp["Enrichment"], ndr["Enrichment"])
        comparisons.append(record)
    if rows:
        write(output / "sldsc_results.tsv", rows)
    if comparisons:
        write(output / "footprint_vs_ndr.tsv", comparisons)
    if missing:
        write(output / "missing.tsv", missing)
    receipt = {
        "expected": 2394, "validated": len(rows), "missing": len(missing),
        "paired_expected": 1197, "paired_completed": len(comparisons),
        "validated_by_panel": dict(Counter(r["panel"] for r in rows)),
        "source_counts": dict(Counter(r["result_source"] for r in rows)),
        "qc_counts": dict(Counter(flag for r in rows for flag in r["qc_flags"].split(";") if flag)),
        "comparison": "Separate baselineLD+FPraw and baselineLD+NDRraw regressions; point-estimate differences",
    }
    (output / "collection.json").write_text(json.dumps(receipt, indent=2)+"\n")
    print(json.dumps(receipt), flush=True)
    if missing:
        sys.exit(1)
    assert len(rows) == 2394 and len(comparisons) == 1197


if __name__ == "__main__":
    collect(Path(sys.argv[1]), Path(sys.argv[2]))
