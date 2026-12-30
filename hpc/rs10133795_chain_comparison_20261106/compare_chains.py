"""Additive, two-locus evidence extraction; original QC and all competitors retained."""
import hashlib
import json
from pathlib import Path
import pandas as pd

B = Path('/__vartfbridge__/work/varTFBridge')
R = B/'rs10133795_chain_comparison_20261106'
E = B/'agent_chorus210_20261106/latest_main_7f0698e/evidence'
O = R/'comparison'
O.mkdir(exist_ok=False)
SOURCES = {}

def read(path):
    SOURCES[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
    return pd.read_csv(path, sep='\t')

def save(d, name):
    d.to_csv(O/name, sep='\t', index=False)

ids = ['rs10133795', 'rs144204502']
d = read(E/'all_component_chain_overlay.tsv.gz')
d = d[d.rsid.isin(ids)].copy()
assert set(d.rsid) == set(ids)
save(d, 'original_chain_rows.tsv')
keys = set(d.variant_key)
mapid = d[['variant_key','rsid']].drop_duplicates()
links = read(E/'re2g_links.tsv.gz')
links = links[links.variant_key.isin(keys)].merge(mapid, validate='many_to_one')
expr = d[['variant_key','gene','target_rep1_TPM','target_rep2_TPM']].drop_duplicates()
links = links.merge(expr, on=['variant_key','gene'], how='left', validate='one_to_one')
save(links, 'all_competing_genes.tsv')
for name in ['motif_hits','chip_hits']:
    f = read(E/(name+'.tsv.gz'))
    save(f[f.variant_key.isin(keys)], name+'.tsv')
tcols = ['rsid','variant_key','motif_id','TF','tf_component','tf_gene_id','ref_score','alt_score','modulation','binding_fraction','start0','end0','complete_in_fp','footprint_id','footprint_start0','footprint_end0','original_FP_motif_assignment','original_FP_primary_TF','component_chip_peak','TF_rep1_TPM','TF_rep2_TPM']
tfs = d[tcols].drop_duplicates()
save(tfs, 'competing_TFs.tsv')
pcols = ['rsid','tf_component','tf_gene_id','gene','target_gene_id','measured','measurement_status','p','knockdown_log2FC','q_all210_pairs','q_expanded_K562_family','perturbation_supported']
p = d[pcols].drop_duplicates()
assert not p.duplicated(['rsid','tf_component','target_gene_id']).any()
save(p, 'perturbation_pairs.tsv')
trans = read(E/'all_linked_gene_transcripts.tsv.gz')
trans = trans[trans.gene_name.isin(links.gene)]
save(trans, 'all_competing_transcripts.tsv')
# Preserve every original genetic/QC field, without filling missing PIP.
g = read(E/'all14_genetic_overlay.tsv.gz')
save(g[g.rsid.isin(ids)], 'all14_genetic_original_overlay.tsv')
otpath = B/'cs210_opentargets_20261105/reports/priority_gene_comparison.tsv'
if otpath.exists():
    ot = read(otpath)
    save(ot[ot.rsid.isin(ids)], 'cached_OpenTargets_gene_comparison.tsv')
summary = {}
for rs, a in d.groupby('rsid'):
    pp = p[p.rsid.eq(rs)]
    summary[rs] = dict(chain_rows=len(a), motif_hypotheses=a.motif_id.nunique(),
        unique_TF_components=a.tf_component.nunique(), target_genes=sorted(a.gene.unique()),
        tested_TF_gene_pairs=int(pp.p.notna().sum()),
        pairs_q_le_005=int(pp.q_expanded_K562_family.le(.05).sum()),
        min_q=float(pp.q_expanded_K562_family.min()),
        AI={k:a.iloc[0][k] for k in ['DNASE_primary_effect','ATAC_primary_effect','legnet_primary_effect']},
        original_QC_preserved=True)
(O/'SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n')
(O/'SOURCE_MANIFEST.json').write_text(json.dumps(dict(sources_sha256=SOURCES,
    Chorus_commit='7f0698e2631097dc835772f8c61723fa394e6948',
    source_kind='frozen project analyses; cached Open Targets retrieval 2026-11-05; no fresh literature search',
    q_family='existing q_expanded_K562_family, not recomputed on selected two variants',
    scope='All released targets retained including low expression; no gene-level TPM inferred from one transcript'),indent=2)+'\n')
print(json.dumps(summary,indent=2))
