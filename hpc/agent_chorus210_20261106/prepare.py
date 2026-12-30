"""Freeze the existing 210-candidate universe and new Chorus contexts on HPC."""
import gzip
import hashlib
import json
import shutil
from pathlib import Path

import pandas as pd
from pyfaidx import Fasta

B = Path('/__vartfbridge__/work/varTFBridge')
R = B / 'agent_chorus210_20261106'
OLD = B / 'cs_210_uniform_scope_20261105'
FASTA = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')


def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda: f.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def save(p, obj):
    p.write_text(json.dumps(obj, indent=2, allow_nan=False) + '\n')


def main():
    for folder in ['inputs', 'evidence', 'metadata', 'predictions', 'small']:
        (R / folder).mkdir(exist_ok=False)
    sources = list((OLD / 'evidence').glob('*.gz')) + [
        OLD / 'inputs/variants.tsv', OLD / 'inputs/sequences.json.gz',
        OLD / 'small/all_210_evidence.tsv', OLD / 'outputs/primary_scores.tsv.gz',
        B / 'cs210_perturbseq_joint_20261105/evidence/all14_genetic_screen_overlay.tsv.gz',
        B / 'cs210_perturbseq_joint_20261105/evidence/all210_unique_pairs.tsv.gz',
        B / 'rs187500777_finemap_20261105/FINAL_SUMMARY.json',
        B / 'rs529511141_finemap_20261105/FINAL_SUMMARY.json',
        B / 'rs144204502_mac_sensitivity_20261103/collection/summary.json',
        B / 'manuscript_evidence_audit_20261102/tables/genetic_stability_summary.tsv',
        B / 'foodie_three_cell_20261020/input/K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz',
        B / 'foodie_three_cell_20261020/resources_v2/input/ENCFF976OKL.bed.gz',
        B / 'foodie_three_cell_projection_20261021/results_v2/identity/motif_identity.tsv',
        B / 'foodie_erythroid14_projection_20261022/results/scaffold/K562.gene_expression.tsv.gz',
        B / 'foodie_erythroid14_projection_20261022/code/run_motif_perturbation_pilot.py',
        R / 'workflow/audit_cs210_uniform.py',
    ]
    save(R / 'metadata/frozen_sources.json', {str(p): sha(p) for p in sources})
    for name in ['variants.tsv', 'sequences.json.gz']:
        shutil.copyfile(OLD / 'inputs' / name, R / 'inputs' / name)
    variants = pd.read_csv(R / 'inputs/variants.tsv', sep='\t', keep_default_na=False)
    assert len(variants) == 210 and variants.variant_key.is_unique
    fa = Fasta(str(FASTA), as_raw=True, sequence_always_upper=True)
    contexts, status = [], []
    for row in variants.itertuples():
        chrom, pos, change = row.variant_key.split(':')
        ref, alt = change.split('>'); p0 = int(pos)-1
        match = str(fa['chr'+chrom][p0:p0+len(ref)]) == ref
        state = 'ready' if match and len(ref) == len(alt) == 1 else 'unsupported_non_SNV' if match else 'reference_mismatch'
        per_variant = []
        if state == 'ready':
            for model, length, shifts in [('chrombpnet', 2114, [-50, 0, 50]), ('legnet', 200, [-20, 0, 20])]:
                for shift in shifts:
                    start = p0-length//2+shift
                    s = str(fa['chr'+chrom][start:start+length]); offset = p0-start
                    assert len(s) == length and s[offset] == ref
                    if set(s)-set('ACGT'):
                        state = 'sequence_context_QC_failed'
                    a = s[:offset]+alt+s[offset+1:]
                    for orientation in ['forward', 'reverse_complement']:
                        rseq, aseq = (s, a) if orientation == 'forward' else tuple(x.translate(str.maketrans('ACGT', 'TGCA'))[::-1] for x in [s, a])
                        per_variant.append(dict(variant_key=row.variant_key, rsid=row.rsid, model=model,
                            chrom='chr'+chrom, position_1based=int(pos), ref_allele=ref, alt_allele=alt,
                            start0=start, end0=start+length, input_length=length,
                            context_shift=shift, orientation=orientation, variant_offset=offset,
                            ref=rseq, alt=aseq, sequence_ref_sha256=hashlib.sha256(rseq.encode()).hexdigest(),
                            sequence_alt_sha256=hashlib.sha256(aseq.encode()).hexdigest()))
        if state == 'ready':
            contexts.extend(per_variant)
        status.append(dict(variant_key=row.variant_key, rsid=row.rsid, new_reference_match=match, new_AI_input_status=state))
    fa.close()
    pd.DataFrame(status).to_csv(R / 'inputs/new_sequence_status.tsv', sep='\t', index=False)
    ready = sorted({x['variant_key'] for x in contexts}, key=lambda k: (int(k.split(':')[0]), int(k.split(':')[1]), k))
    for x in contexts:
        x['shard'] = ready.index(x['variant_key']) % 8
    with gzip.open(R / 'inputs/chorus_sequences.json.gz', 'wt') as f:
        json.dump(contexts, f)
    assert len(ready) == 193 and len(contexts) == 193*12
    save(R / 'metadata/PREPARED.json', dict(variants=210, scorable=len(ready), non_SNV=17,
         expected_AI_rows=len(ready)*18, expected_array_tasks=24, shards_per_endpoint=8,
         fasta=str(FASTA), fasta_fai_sha256=sha(str(FASTA)+'.fai'),
         ref_checks='All 210 REF spans checked against actual FASTA; complete new sequence hashes retained',
         sequences_sha256=sha(R/'inputs/chorus_sequences.json.gz'),
         scope='Frozen 210 multi-member-CS FOODIE candidates; not all project candidates or singleton loci'))
    print('PREPARED', len(ready), 'SNVs; 17 non-SNVs preserved', flush=True)


if __name__ == '__main__':
    main()
