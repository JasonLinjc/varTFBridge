"""Freeze a bounded, additive three-locus ISM and competing-gene analysis."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import sys
import time

import pandas as pd
from pyfaidx import Fasta

B = Path('/__vartfbridge__/work/varTFBridge')
OLD = B / 'erythroid14_gwfm_missing_local_alphagenome_20260920'
E = B / 'agent_chorus210_20261106/evidence'
sys.path.insert(0, str(OLD))
import predict_significant_local as old


def sha(path):
    return old.sha(path)


def merged(intervals):
    result = []
    for a, b in sorted(set(intervals)):
        if result and a <= result[-1][1]:
            result[-1][1] = max(result[-1][1], b)
        else:
            result.append([a, b])
    return result


def main(root):
    out = root / 'inputs'
    out.mkdir(parents=True, exist_ok=False)
    cases = [
        ('rs10133795', '14:23280407:A>T', 'K562_fp_0039246'),
        ('rs144204502', '17:78187152:C>T', 'K562_fp_0049210'),
        ('rs187500777', '10:69315762:A>G', 'K562_fp_0030549'),
    ]
    fp_path = B / 'foodie_three_cell_20261020/input/K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz'
    fp = pd.read_csv(fp_path, sep='\t', low_memory=False).set_index('footprint_id')
    scope = pd.read_csv(E / 'uniform_scope.tsv', sep='\t', keep_default_na=False).set_index('rsid')
    links = pd.read_csv(E / 're2g_links.tsv.gz', sep='\t', keep_default_na=False)
    motif = pd.read_csv(E / 'motif_hits.tsv.gz', sep='\t', keep_default_na=False)
    transcripts = pd.read_csv(E / 'all_linked_gene_transcripts.tsv.gz', sep='\t', keep_default_na=False)
    catalog = json.loads(Path(old.METADATA).read_text())
    chrom_tracks = json.loads((OLD / 'tracks.json').read_text())
    # Keep all original chromatin tracks for a baseline check; ISM saves all TF
    # tracks, and reports the prespecified usable motif families separately.
    chrom_tracks = [t for t in chrom_tracks if t['scorer'] != 'CHIP_HISTONE']
    expr_tracks = [dict(scorer=t['output_type'], track_index=t['local_index'],
                        name=t['name'], strand=t['strand'], ontology_curie='EFO:0002067')
                   for t in catalog if t['output_type'] in ('CAGE', 'RNA_SEQ')
                   and 'EFO:0002067' in t['name']]
    assert len(expr_tracks) == 7
    fasta = Fasta(old.FASTA, as_raw=True, sequence_always_upper=True, rebuild=False)
    records = []
    for rsid, key, fpid in cases:
        c, pos, alleles = key.split(':')
        ref, alt = alleles.split('>')
        pos = int(pos)
        f = fp.loc[fpid]
        assert f['Chrom'] == 'chr' + c and int(f['Start']) <= pos - 1 < int(f['End'])
        assert fasta['chr' + c][pos-1:pos] == ref
        start, end = int(f['Start']) - 10, int(f['End']) + 10
        local_seq = fasta['chr' + c][start:end]
        assert set(local_seq) <= set('ACGT')
        genes = sorted(links.loc[links.variant_key.eq(key), 'gene'].unique())
        records.append(dict(rsid=rsid, variant_key=key, chrom='chr'+c, pos=pos,
                            ref=ref, alt=alt, footprint_id=fpid,
                            fp_start0=int(f['Start']), fp_end0=int(f['End']),
                            scan_start0=start, scan_end0=end, local_reference=local_seq,
                            original_motif_status=f['motif_assignment_status'],
                            usable_TFs=scope.loc[rsid, 'usable_TFs'], genes=genes,
                            expected_mutants_per_background=3*(end-start)))
    keys = [r['variant_key'] for r in records]
    genes = sorted({g for r in records for g in r['genes']})
    assert len(genes) == 15
    links[links.variant_key.isin(keys)].to_csv(out/'re2g_links.tsv', sep='\t', index=False)
    motif[motif.variant_key.isin(keys)].to_csv(out/'motifs.tsv', sep='\t', index=False)
    transcripts[transcripts.gene_name.isin(genes)].to_csv(out/'transcripts.tsv', sep='\t', index=False)
    # GENCODE v49 identifiers are retained alongside old rE2G identifiers.
    gtf = Path('/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.annotation.gtf')
    gene_meta, exons, current_tx = {}, {}, []
    id_to_names = {}
    for row in links[links.variant_key.isin(keys)].itertuples():
        id_to_names.setdefault(str(row.gene_id).split('.')[0], set()).add(row.gene)
    with gtf.open() as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if fields[2] not in ('gene', 'exon', 'transcript'):
                continue
            match = re.search(r'gene_name "([^"]+)"', fields[8])
            gid_match = re.search(r'gene_id "([^"]+)"', fields[8])
            if not match or not gid_match:
                continue
            gid = gid_match[1]
            names = ({match[1]} if match[1] in genes else id_to_names.get(gid.split('.')[0], set()))
            if not names:
                continue
            assert len(names) == 1, (gid, names)
            name = next(iter(names))
            if fields[2] == 'gene':
                assert name not in gene_meta, name
                gene_meta[name] = dict(gene=name, gene_id=gid, current_gene_name=match[1], chrom=fields[0], strand=fields[6])
            elif fields[2] == 'exon':
                exons.setdefault(name, []).append((int(fields[3])-1, int(fields[4])))
            else:
                tid = re.search(r'transcript_id "([^"]+)"', fields[8])[1]
                current_tx.append(dict(gene_name=name, current_gene_name=match[1], gene_id=gid,
                                       transcript_id=tid, strand=fields[6],
                                       tss0=int(fields[3])-1 if fields[6]=='+' else int(fields[4])-1,
                                       tags=';'.join(re.findall(r'tag "([^"]+)"', fields[8]))))
    assert set(gene_meta) == set(exons)
    current_tx = pd.DataFrame(current_tx)
    current_tx.to_csv(out/'gencode49_transcripts.tsv', sep='\t', index=False)
    missing = []
    endpoints = []
    for r in records:
        for gene in r['genes']:
            if gene not in gene_meta:
                missing.append(dict(rsid=r['rsid'],gene=gene,status='no_GENCODE49_gene_match_by_symbol_or_stable_gene_id'))
                continue
            gm = gene_meta[gene]
            assert gm['chrom'] == r['chrom']
            endpoints.append(dict(rsid=r['rsid'], endpoint_id=f'RNA_SEQ:{gene}',
                                  scorer='RNA_SEQ', intervals=merged(exons[gene]), **gm))
            tx = current_tx[current_tx.gene_name.eq(gene)]
            assert len(tx), gene
            for (tss, strand), group in tx.groupby(['tss0', 'strand']):
                assert strand == gm['strand']
                endpoints.append(dict(rsid=r['rsid'], endpoint_id=f'CAGE:{gene}:{tss}:{strand}',
                                      scorer='CAGE', intervals=[[int(tss)-250, int(tss)+251]],
                                      tss0=int(tss), transcript_ids=';'.join(sorted(group.transcript_id.unique())),
                                      tags=';'.join(sorted(group.tags.unique())), **gm))
    (out/'unmapped_gene_annotations.json').write_text(json.dumps(missing,indent=2)+'\n')
    for name, value in [('cases.json', records), ('chrom_tracks.json', chrom_tracks),
                        ('expression_tracks.json', expr_tracks), ('endpoints.json', endpoints)]:
        (out/name).write_text(json.dumps(value, indent=2)+'\n')
    sources = [fp_path, E/'uniform_scope.tsv', E/'re2g_links.tsv.gz', E/'motif_hits.tsv.gz',
               E/'all_linked_gene_transcripts.tsv.gz', Path(old.METADATA), gtf, OLD/'manifest.json']
    manifest = dict(created_unix=time.time(), cases=3, genes=len(genes), annotated_genes=len(gene_meta),
                    expected_mutants=sum(2*r['expected_mutants_per_background'] for r in records),
                    context_bp=old.LENGTH, scan_flank_bp=10, expression_shifts=[-128,0,128],
                    orientation='forward', expression_resolution_bp=1,
                    expression_score='log2(1+ALT_sum)-log2(1+REF_sum)',
                    ism_score='log2(1+mutant_sum)-log2(1+own_background_sum)',
                    expression_windows='same-strand TSS +/-250 bp CAGE; gene exon union RNA; unstranded RNA supplementary',
                    partial_window_rule='NA; no silently truncated expression endpoint',
                    focal_base_rule='retain alternatives, but exclude focal base from conditional landscape differences',
                    route='direct AlphaGenome PyTorch; Chorus unavailable in this environment (missing compatible pysam)',
                    chorus_main_checked='7f0698e2631097dc835772f8c61723fa394e6948',
                    sources={str(p):sha(p) for p in sources},
                    files={p.name:sha(p) for p in out.iterdir() if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    print(json.dumps({k:manifest[k] for k in ['cases','genes','expected_mutants']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, required=True)
    main(parser.parse_args().root)
