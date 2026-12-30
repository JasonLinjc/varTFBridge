"""Audit two candidate chains from frozen sources; never modify source QC/PIPs."""
import argparse
import csv
import gzip
import hashlib
import json
import re
from pathlib import Path


def read_rows(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def write_rows(path, rows):
    if not rows:
        return
    columns = list(dict.fromkeys(k for row in rows for k in row))
    with open(path, 'w') as handle:
        writer = csv.DictWriter(handle, columns, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    b, out = args.project, args.out
    out.mkdir(parents=True, exist_ok=True)
    candidates = {'rs144204502': ('MCV', '17:78187152:C>T', ['TK1', 'AFMID']),
                  'rs34651': ('RBCDW', '5:72848178:C>T', ['TNPO1', 'FCHO2'])}
    keys = {v[1] for v in candidates.values()}
    sources = []
    for name, rel, key in [
        ('chain_evidence', 'cs210_perturbseq_joint_20261105/evidence/all_component_chain_overlay.tsv.gz', 'rsid'),
        ('ai_readouts', 'cs_210_uniform_scope_20261105/outputs/primary_scores.tsv.gz', 'candidate_key'),
        ('chip_hits', 'cs_210_uniform_scope_20261105/evidence/chip_hits.tsv.gz', 'variant_key')]:
        path = b / rel
        sources.append(path)
        selected = [r for r in read_rows(path) if r.get(key) in set(candidates) | keys]
        assert selected, (name, key)
        write_rows(out / f'{name}.tsv', selected)
    ot = b / 'cs210_opentargets_20261105'
    signals, colocs = [], []
    for rs, (trait, variant, genes) in candidates.items():
        path = ot / 'variants' / f'{rs}.json'
        sources.append(path)
        data = json.loads(path.read_text())
        assert data['variant_key'] == variant and data['rsid_confirmed']
        for r in data['rows']:
            label = r['study']['traitFromSource']
            matched = bool(re.search('mean (corpuscular|cell) volume', label, re.I)) if trait == 'MCV' else bool(re.search('(red (blood )?cell|erythrocyte).*(distribution|diameter) width', label, re.I))
            if not matched:
                continue
            path = ot / 'signals' / (r['studyLocusId'] + '.json')
            sources.append(path)
            s = json.loads(path.read_text())
            shared = dict(rsid=rs, project_trait=trait, OT_trait=label,
                          GWAS_signal=r['studyLocusId'], study_id=r['study']['id'],
                          OT_PIP=r['OT_PIP'], fine_mapping_method=r['finemappingMethod'],
                          GWAS_QC=json.dumps(r['qualityControls']),
                          study_QC=json.dumps(r['study']['qualityControls']),
                          cohorts=json.dumps(r['study'].get('cohorts')),
                          transformed_or_stratified=r.get('transformed_or_stratified'))
            l2g = {x['target']['approvedSymbol']: x['score'] for x in s['l2g']}
            signals.append(dict(shared, **{gene + '_L2G': l2g.get(gene) for gene in genes}))
            for c in s['coloc']:
                q = c['otherStudyLocus']
                st = q['study']
                target = st.get('target') or {}
                gene = target.get('approvedSymbol')
                if gene not in genes:
                    continue
                tissue = (st.get('biosample') or {}).get('biosampleName') or ''
                sid = st['id']
                resolution = 'transcript' if '_tx_' in sid else 'exon' if '_exon_' in sid else 'gene_or_other'
                tissue_class = ('erythroid_or_K562' if re.search('erythro|K562', tissue, re.I) else
                                'LCL' if 'lymphoblastoid' in tissue.lower() else
                                'blood_or_immune' if re.search('blood|monocyte|lymphocyte|spleen|CD[0-9]', tissue, re.I) else 'other')
                colocs.append(dict(shared, gene=gene, L2G=l2g.get(gene),
                                   qtl_signal=q['studyLocusId'], qtl_study=sid,
                                   qtl_type=st['studyType'], resolution=resolution,
                                   tissue=tissue, tissue_class=tissue_class,
                                   method=c['colocalisationMethod'], H4=c.get('h4'), H3=c.get('h3'),
                                   CLPP=c.get('clpp'), n_colocalising=c.get('numberColocalisingVariants'),
                                   qtl_locus_QC=json.dumps(q['qualityControls']),
                                   qtl_study_QC=json.dumps(st['qualityControls'])))
    unique = {(r['GWAS_signal'], r['qtl_signal'], r['gene'], r['method']): r for r in colocs}
    colocs = list(unique.values())
    write_rows(out / 'matched_trait_signals.tsv', signals)
    write_rows(out / 'matched_trait_coloc.tsv', colocs)
    groups = {}
    for r in colocs:
        group = (r['rsid'], r['gene'], r['tissue'], r['resolution'], r['method'])
        groups.setdefault(group, []).append(r)
    summaries = []
    for group, rows in groups.items():
        best = max(rows, key=lambda r: (r['H4'] if r['H4'] is not None else -1, r['CLPP'] or 0))
        summaries.append(dict(best, n_GWAS_signals=len({r['GWAS_signal'] for r in rows}),
                              n_QTL_signals=len({r['qtl_signal'] for r in rows}),
                              n_H4_ge08=sum((r['H4'] or 0) >= .8 for r in rows)))
    write_rows(out / 'coloc_tissue_summary.tsv', sorted(summaries, key=lambda r: (r['rsid'],r['gene'],r['tissue'])))
    manifest = []
    for p in sorted(set(sources)):
        h = hashlib.sha256()
        with open(p, 'rb') as f:
            for block in iter(lambda: f.read(1048576), b''):
                h.update(block)
        manifest.append({'path': str(p), 'bytes': p.stat().st_size, 'sha256': h.hexdigest()})
    (out / 'SOURCE_MANIFEST.json').write_text(json.dumps(manifest, indent=2))
    print(json.dumps({'signals': len(signals), 'colocs': len(colocs), 'tissue_summaries': len(summaries)}))
    for rs, (_, _, genes) in candidates.items():
        for gene in genes:
            rows = [r for r in colocs if r['rsid'] == rs and r['gene'] == gene]
            print(rs, gene, 'coloc_rows', len(rows))
            for tissue_class in ['erythroid_or_K562','blood_or_immune','LCL','other']:
                selected = [r for r in rows if r['tissue_class'] == tissue_class]
                if selected:
                    r = max(selected, key=lambda r: (r['H4'] or 0, r['CLPP'] or 0))
                    print(tissue_class, json.dumps({k:r[k] for k in ['GWAS_signal','OT_PIP','gene','tissue','resolution','qtl_study','qtl_signal','H4','H3','CLPP']}))


if __name__ == '__main__':
    main()
