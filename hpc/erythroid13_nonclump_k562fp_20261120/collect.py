"""Collect the 78 immutable reads and join archived evidence by locus and allele."""
import csv
import gzip
import json
from collections import Counter
from pathlib import Path

run = Path(__file__).resolve().parent
project = run.parent
out = run / 'collection'
out.mkdir(exist_ok=True)


def rows(path):
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rt') as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def write(name, data):
    data = list(data)
    if not data:
        raise ValueError(name)
    path = out / name
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'xt') as stream:
        fields = dict.fromkeys(k for row in data for k in row)
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)


parts = [json.loads((run / 'parts' / f'{i}.json').read_text()) for i in range(78)]
regions = [r for part in parts for r in part['regions']]
raw_hits = [r for part in parts for r in part['hits']]
inventory = project / 'foodie210_erythroid14_ld_audit_20261113/inventory/panel_ld_inventory.tsv'
expected = {(r['trait'], r['locus_id']) for r in rows(inventory) if r['trait'] != 'MCH'}
index = {(r['trait'], r['locus']): r for r in regions}
assert expected == index.keys() and len(index) == len(regions)
source_qc = project / 'foodie82_finemap_cells_20261120/collection/source_region_qc.tsv.gz'
for row in rows(source_qc):
    key = row['source_trait'], row['locus_id']
    if row['panel'] == 'erythroid14_regenie' and key in index:
        region = index[key]
        assert 'prior_release_status' not in region
        for k in ['prior_qc', 'prior_release_status', 'screen_qc', 'screen_reason']:
            region[k] = row[k]
write('region_qc.tsv.gz', sorted(regions, key=lambda r: (r['trait'], r['locus'])))
hits = [h for h in raw_hits if h['identity_checked'] and h['overlap'] == 'anchor'
        and h['r2_lead'] is not None and h['r2_lead'] < .1]
summary = []
for trait in sorted({r['trait'] for r in regions}):
    part = [r for r in regions if r['trait'] == trait]
    counts = Counter(r['status'] for r in part)
    summary.append(dict(trait=trait, regions=len(part), **counts,
                        **{k: sum(r[k] for r in part) for k in ('dual','nonclump','mac_af','fp_tested')},
                        eligible=sum(h['trait']==trait for h in hits)))
for r in summary:
    for k in {r['status'] for r in regions}:
        r.setdefault(k, 0)
write('trait_counts.tsv', summary)
source = project / 'high_pip_motif_audit_20261120'
original = {(r['locus_id'],r['rsid']): r for r in rows(source/'original_fits.tsv')}
for h in hits:
    region = index[h['trait'], h['locus']]
    for k in ['branch','source','iterations','boundary_review','causal_limit_review','rss_mismatch_status',
              'FM_MAP_k','FM_cap','FM_cap_mass','prior_qc','prior_release_status','screen_qc','screen_reason']:
        h[k] = region.get(k)
    orig = original[h['locus'], h['rsid']]
    assert orig['ref'] == h['REF'] and orig['alt'] == h['ALT'] and abs(float(orig['finemap_pip'])-h['FM_PIP'])<1e-8
    for k in ['variant_key','beta','effect_allele','finemap_map_cs','frozen_candidate_qc','frozen_audit_usable']:
        h[k]=orig[k]
write('eligible.tsv', hits)
ids = {f"{h['chrom'][3:]}_{h['pos']}_{h['REF']}_{h['ALT']}" for h in hits}
rsids = {h['rsid'] for h in hits}
for name in ['strict_effects','direct_links','site_scores']:
    write(name+'.tsv',(r for r in rows(source/(name+'.tsv')) if r['id'] in ids and r['cell']=='K562'))
archive = project/'cs_210_uniform_scope_20261105/evidence'
write('score_based_motifs.tsv',(r for r in rows(archive/'motif_hits.tsv.gz') if r['rsid'] in rsids))
write('target_gene_OT.tsv',(r for r in rows(project/'foodie984_opentargets_20261120/collection/trait_variant_summary.tsv')
                           if r['id'] in ids and r['trait']=='immature_reticulocyte_fraction'))
fields = ['rsid','TF','motif_id','gene','score','TF_rep1_TPM','TF_rep2_TPM','target_rep1_TPM','target_rep2_TPM',
          'measurement_status','q_all210_pairs','q_K562_candidate_pairs','current_genetic_review','current_exact_pair_support']
write('archived_tf_gene_support.tsv',({k:r[k] for k in fields} for r in rows(
    project/'foodie210_evidence_tiers_20261106/evidence/all1450_chain_tier_overlay.tsv.gz')
    if r['rsid'] in rsids and r['TF'] in ('CTCFL','MAZ','VEZF1')))
print(len(regions), len(hits), dict(Counter(r['status'] for r in regions)))
