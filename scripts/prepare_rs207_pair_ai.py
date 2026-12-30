#!/usr/bin/env python3
"""Freeze the two rs2072596-locus candidates plus two old-score sentinels for identical AI inference."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil

import pandas as pd
from pyfaidx import Fasta


EXPECTED = {"rs80326512": "19:12883804:C>T", "rs2072596": "19:12885686:A>G"}
SENTINELS = {"rs144204502": "17:78187152:C>T", "rs4332427": "10:24569461:A>G"}


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda: f.read(2**20), b""):
            h.update(b)
    return h.hexdigest()


def sequence_pair(fa, key, length, shift=0):
    c, pos, alleles = key.split(":")
    ref, alt = alleles.split(">")
    assert len(ref) == len(alt) == 1 and ref != alt and set(ref + alt) <= set("ACGT")
    offset = length // 2 + shift
    start = int(pos) - 1 - offset
    seq = str(fa["chr" + c][start:start + length]).upper()
    assert len(seq) == length and set(seq) <= set("ACGT") and seq[offset] == ref, key
    alternate = seq[:offset] + alt + seq[offset + 1:]
    assert sum(a != b for a, b in zip(seq, alternate)) == 1
    return dict(ref=seq, alt=alternate, offset=offset,
                ref_sha256=hashlib.sha256(seq.encode()).hexdigest(),
                alt_sha256=hashlib.sha256(alternate.encode()).hexdigest())


def main(a):
    a.run.mkdir(parents=True, exist_ok=False)
    for name in ("inputs", "outputs", "metadata", "workflow", "logs", "models"):
        (a.run / name).mkdir()
    source = a.base / "candidate_finemap_panel_20261102/pair_FOODIE_motif_AI_comparison.json"
    d = json.loads(source.read_text())
    assert {r["rsid"]: r["variant_key"] for r in d} == EXPECTED
    old = a.base / "foodie702_four_models_20260924"
    prior = pd.read_csv(old / "outputs/primary_edit_scores.tsv.gz", sep="\t", keep_default_na=False)
    rows = []
    for role, pairs in (("new_candidate", EXPECTED), ("frozen_score_sentinel", SENTINELS)):
        for rsid, key in pairs.items():
            c, pos, alleles = key.split(":")
            ref, alt = alleles.split(">")
            rows.append(dict(candidate_key=key, variant_key=key, edit_id=key + "__edit1", match_key=key,
                             chrom=c, pos=int(pos), ref=ref, alt=alt, gwfm_ids=rsid,
                             interpretation="resolved", role=role, foodie_id="", max_pip="not_used_for_AI"))
    fa = Fasta(str(a.fasta), as_raw=True, sequence_always_upper=True)
    sequences = []
    for row in rows:
        sequences.append(dict(**row, long=sequence_pair(fa, row["match_key"], 2114),
                              short={str(s): sequence_pair(fa, row["match_key"], 200, s) for s in (0, -20, 20)}))
    fa.close()
    # Old sentinels must have bit-identical genomic inputs before inference.
    with gzip.open(old / "inputs/sequences.json.gz", "rt") as f:
        oldseq = {r["match_key"]: r for r in json.load(f)}
    for r in sequences:
        if r["role"] == "frozen_score_sentinel":
            assert r["long"] == oldseq[r["match_key"]]["long"]
            assert r["short"] == oldseq[r["match_key"]]["short"]
    with gzip.open(a.run / "inputs/sequences.json.gz", "wt") as f:
        json.dump(sequences, f)
    pd.DataFrame(rows).to_csv(a.run / "inputs/edits.tsv", sep="\t", index=False)
    sentinel_scores = prior.loc[prior.match_key.isin(SENTINELS.values())]
    assert len(sentinel_scores) == 12
    sentinel_scores.to_csv(a.run / "inputs/old_sentinel_primary_scores.tsv", sep="\t", index=False)
    # Preserve the validated scorer byte-for-byte; only the cohort-aware collector is new.
    scorer = old / "workflow/score.py"
    shutil.copy2(scorer, a.run / "workflow/score.py")
    shutil.copy2(old / "workflow/run.sh", a.run / "workflow/run.sh")
    models = {}
    for p in sorted((old / "models").iterdir()):
        (a.run / "models" / p.name).symlink_to(p)
        models[p.name] = dict(source=str(p), sha256=sha(p))
    protected = {str(p): sha(p) for p in [old / "outputs/primary_edit_scores.tsv.gz",
                 old / "metadata/summary.json", source,
                 a.base / "dnase_peak_dual28_review_20261026/curated/variant28_curated_review.tsv"]}
    manifest = dict(status="frozen_reference_checked", candidates=2, sentinels=2, total_edits=4,
                    expected_new_primary_scores=12, expected_all_primary_scores=24, expected_all_context_rows=80,
                    scorer_source=str(scorer), scorer_sha256=sha(scorer), models=models,
                    source=str(source), source_sha256=sha(source), reference=str(a.fasta),
                    reference_size=a.fasta.stat().st_size,
                    sequences_sha256=sha(a.run / "inputs/sequences.json.gz"), old_results_sha256=protected,
                    reporter_positions=[80, 100, 120], reporter_orientation="reverse genomic insert; native vector flanks unchanged",
                    accessibility_positions="centered only, forward and reverse; positional robustness not assessed",
                    score_policy="same checkpoints and native units; no new training, no cross-model magnitude averaging",
                    sequence_regression_sentinels="bit_identical_to_previous_run")
    (a.run / "metadata/input_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({k: v for k, v in manifest.items() if k not in ("models", "old_results_sha256")}), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--base", type=Path, default=Path("/__vartfbridge__/work/varTFBridge"))
    p.add_argument("--fasta", type=Path, default=Path("/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa"))
    main(p.parse_args())
