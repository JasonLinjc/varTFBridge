#!/usr/bin/env python3
"""Prepare unfiltered regional REGENIE/GTEx inputs on HPC, with exact alleles."""
import argparse
import csv
import gzip
import hashlib
import json
import re
import subprocess
import time
import zlib
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
import pysam
import pysam.bcftools

FASTA = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')
GTF = Path('/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.genes.gtf')
SOURCES = Path('/__vartfbridge__/work/erythroid14_regenie_gwfm_hg38_20260915/source')
MCH = Path('/__vartfbridge__/work/mch_regenie_strand_harmonized_20260912/source/MCH.site_all_site_all_var_result.2025-08-06.txt')
TRAITS = ['HC', 'HLDRC', 'HLSRP', 'HP', 'IRF', 'MCH', 'MCHC', 'MCV', 'MRV', 'MSCV', 'RBC', 'RBCDW', 'RC', 'RP']
TISSUES = ['Whole_Blood', 'Spleen', 'Cells_EBV-transformed_lymphocytes']
BRAINS = ['Brain_Nucleus_accumbens_basal_ganglia', 'Brain_Cerebellum']
MANIFEST_URL = 'https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths_imported.tsv'
TABIX = '/__vartfbridge__/shared/software/Miniconda3/bin/tabix'


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def save_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, default=str) + '\n')


def init(root):
    for name in ['metadata', 'gwas', 'eqtl', 'logs', 'qc', 'normalized', 'comparisons', 'results']:
        (root / name).mkdir(exist_ok=True)
    pairs = pd.read_csv(root / 'candidate_pairs.tsv', sep='\t')
    legacy = json.loads((root / 'legacy_gene_id_lookup.json').read_text())
    genes = {}
    with GTF.open() as f:
        for line in f:
            if line.startswith('#'):
                continue
            x = line.rstrip().split('\t')
            attrs = dict(re.findall(r'(\w+) "([^"]+)"', x[8]))
            if x[2] == 'gene' and attrs.get('gene_name') in set(pairs.gene):
                genes.setdefault(attrs['gene_name'], set()).add(attrs['gene_id'].split('.')[0])
    mappings = {}
    for name in pairs.gene.unique():
        ids = genes.get(name, set()) or set(legacy.get(name, []))
        if len(ids) != 1:
            raise ValueError(f'Unresolved/ambiguous gene {name}: {ids}')
        mappings[name] = (next(iter(ids)), 'GENCODE_v49' if name in genes else 'legacy_stable_Ensembl_ID')
    pairs['gene_id'] = pairs.gene.map(lambda n: mappings[n][0])
    pairs['gene_id_source'] = pairs.gene.map(lambda n: mappings[n][1])
    pairs['chrom'] = pairs.variant_key.str.split(':').str[0].astype(int)
    pairs['pos'] = pairs.variant_key.str.split(':').str[1].astype(int)
    # Merge the two KCNN4 candidates into one locus and one set of tests.
    priority = ['rs144204502', 'rs10058783', 'rs563995', 'rs11864973', 'rs79548834', 'rs12800883', 'rs6807275', 'rs117525671']
    regions = []
    for variant in priority:
        row = pairs.loc[pairs.variant.eq(variant)].iloc[0]
        loc = f'chr{row.chrom}_{row.pos}'
        selected = pairs.chrom.eq(row.chrom) & (pairs.pos - row.pos).abs().le(100)
        pairs.loc[selected, 'locus'] = loc
        regions.append(dict(locus=loc, chrom=int(row.chrom), center=int(row.pos),
                            start=max(1, int(row.pos)-1000000), end=int(row.pos)+1000000))
    assert pairs.locus.notna().all()
    pairs.to_csv(root / 'metadata/pairs.tsv', sep='\t', index=False)
    pd.DataFrame(regions).to_csv(root / 'metadata/regions.tsv', sep='\t', index=False)
    with urlopen(MANIFEST_URL, timeout=60) as response:
        (root / 'metadata/gtex_imported_manifest.tsv').write_bytes(response.read())
    manifest = pd.read_csv(root / 'metadata/gtex_imported_manifest.tsv', sep='\t')
    manifest = manifest.loc[manifest.study.eq('GTEx_V8') & manifest.quant_method.eq('ge')].set_index('qtl_group')
    queries = []
    for reg in regions:
        tissues = TISSUES + (BRAINS if reg['chrom'] == 17 else [])
        for tissue in tissues:
            queries.append(dict(**reg, tissue=tissue, url=manifest.loc[tissue, 'ftp_path'].replace('ftp://ftp.ebi.ac.uk', 'https://ftp.ebi.ac.uk')))
    pd.DataFrame(queries).to_csv(root / 'metadata/queries.tsv', sep='\t', index=False)
    sources = []
    for trait in TRAITS:
        path = MCH if trait == 'MCH' else SOURCES / f'{trait}.site_all_site_all_var_result.2025-08-06.txt'
        sources.append(dict(trait=trait, path=str(path), bytes=path.stat().st_size))
    pd.DataFrame(sources).to_csv(root / 'metadata/sources.tsv', sep='\t', index=False)
    save_json(root / 'metadata/design.json', dict(
        method='coloc.abf, single causal signal per trait per window',
        traits=TRAITS, primary_half_window_bp=500000, sensitivity_half_window_bp=1000000,
        p1=1e-4, p2=1e-4, p12=[1e-6, 1e-5, 1e-4],
        trait_sd='Estimated separately from observed SE, MAF and per-variant N; no assumed unit variance',
        variants='All valid regional additive statistics, no P/PIP/MAF significance selection; exact normalized hg38 REF/ALT',
        reference=str(FASTA), gene_annotation=str(GTF), queries=len(queries),
        genes=pairs.gene.nunique(), pairs=len(pairs), loci=len(regions),
        gtex_manifest_url=MANIFEST_URL, gtex_manifest_sha256=sha256(root/'metadata/gtex_imported_manifest.tsv'),
        limitation='Exploratory shortlist analysis; not SuSiE-coloc; GTEx is not purified erythroid tissue'))
    print((root/'metadata/design.json').read_text(), flush=True)


def normalize(frame, root, name):
    """REF validate and bcftools-normalize on disk; retain original row indices."""
    if frame.empty:
        frame['key'] = pd.Series(dtype=str)
        frame['normalized_pos'] = pd.Series(dtype=int)
        return frame, dict(input_rows=0, retained_rows=0)
    input_rows = len(frame)
    fasta = pysam.FastaFile(str(FASTA))
    frame = frame.copy().reset_index(drop=True)
    work = root/'normalized'/name
    work.mkdir(exist_ok=True)
    vcf = work/'input.vcf'
    valid = []
    with vcf.open('w') as f:
        f.write('##fileformat=VCFv4.2\n')
        for chrom in sorted(frame.chrom.unique()):
            f.write(f'##contig=<ID=chr{chrom},length={fasta.get_reference_length("chr"+str(chrom))}>\n')
        f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for i, row in enumerate(frame.itertuples(index=False)):
            ref, alt = str(row.ref).upper(), str(row.alt).upper()
            if not re.fullmatch('[ACGT]+', ref) or not re.fullmatch('[ACGT]+', alt) or ref == alt:
                continue
            observed = fasta.fetch('chr'+str(row.chrom), int(row.pos)-1, int(row.pos)-1+len(ref)).upper()
            if observed != ref:
                continue
            valid.append(i)
            f.write(f'chr{row.chrom}\t{row.pos}\t{i}\t{ref}\t{alt}\t.\tPASS\t.\n')
    out = work/'normalized.vcf'
    pysam.bcftools.norm('-f', str(FASTA), '-c', 'e', '-Ov', '-o', str(out), str(vcf), catch_stdout=False)
    mapping = {}
    with out.open() as f:
        for line in f:
            if line.startswith('#'):
                continue
            x = line.split('\t')
            mapping[int(x[2])] = (f'{x[0].removeprefix("chr")}:{x[1]}:{x[3]}>{x[4]}', int(x[1]))
    frame = frame.loc[sorted(mapping)].copy()
    frame['key'] = [mapping[i][0] for i in frame.index]
    frame['normalized_pos'] = [mapping[i][1] for i in frame.index]
    # Multiple rsIDs for identical eQTL rows are expected; conflicting duplicate
    # associations are excluded rather than arbitrarily choosing one statistic.
    subset = ['key'] + (['gene_id'] if 'gene_id' in frame else [])
    unique_stats = frame.drop_duplicates(subset + ['beta', 'se', 'n', 'maf'])
    ambiguous = unique_stats.duplicated(subset, keep=False)
    conflicts = unique_stats.loc[ambiguous, subset].drop_duplicates()
    if len(conflicts):
        bad = pd.MultiIndex.from_frame(conflicts)
        unique_stats = unique_stats.loc[~pd.MultiIndex.from_frame(unique_stats[subset]).isin(bad)]
    result = unique_stats.drop_duplicates(subset).copy()
    qc = dict(input_rows=input_rows, reference_valid_rows=len(valid),
              normalized_rows=len(frame), conflicting_duplicate_keys=len(conflicts), retained_rows=len(result))
    fasta.close()
    return result, qc


def extract(root, trait):
    target = root/'gwas'/f'{trait}.tsv.gz'
    if target.exists() and (root/'qc'/f'gwas_{trait}.json').exists():
        return
    sources = pd.read_csv(root/'metadata/sources.tsv', sep='\t').set_index('trait')
    source = Path(sources.loc[trait, 'path'])
    if source.stat().st_size != sources.loc[trait, 'bytes']:
        raise ValueError('Source file changed')
    regions = pd.read_csv(root/'metadata/regions.tsv', sep='\t')
    cols = ['CHROM','GENPOS','ID','ALLELE0','ALLELE1','A1FREQ','N','TEST','BETA','SE','p_regenie']
    parts, total = [], 0
    for chunk in pd.read_csv(source, sep='\t', usecols=cols, dtype=str, chunksize=250000):
        total += len(chunk)
        chrom = pd.to_numeric(chunk.CHROM, errors='coerce')
        pos = pd.to_numeric(chunk.GENPOS, errors='coerce')
        keep = pd.Series(False, index=chunk.index)
        for row in regions.itertuples(index=False):
            keep |= chrom.eq(row.chrom) & pos.between(row.start, row.end)
        part = chunk.loc[keep & chunk.TEST.eq('ADD')].copy()
        if len(part):
            parts.append(part)
    raw = pd.concat(parts, ignore_index=True)
    frame = raw.rename(columns=dict(CHROM='chrom', GENPOS='pos', ID='source_id', ALLELE0='ref', ALLELE1='alt', A1FREQ='af', N='n', BETA='beta', SE='se', p_regenie='p'))
    for col in ['chrom','pos','af','n','beta','se','p']:
        frame[col] = pd.to_numeric(frame[col], errors='coerce')
    good = np.isfinite(frame[['chrom','pos','af','n','beta','se']]).all(axis=1) & frame.af.between(0,1,inclusive='neither') & frame.se.gt(0) & frame.n.gt(2)
    frame = frame.loc[good].copy()
    frame[['chrom','pos']] = frame[['chrom','pos']].astype(int)
    frame['maf'] = np.minimum(frame.af, 1-frame.af)
    # REGENIE ALLELE0 is the source reference allele; REF failures are excluded,
    # never complemented or swapped on an assumption, and counted explicitly.
    before = len(frame)
    frame, qc = normalize(frame, root, f'gwas_{trait}')
    frame.to_csv(target.with_suffix('.tmp.gz'), sep='\t', index=False)
    target.with_suffix('.tmp.gz').replace(target)
    qc.update(trait=trait, total_source_rows=total, regional_additive_rows=len(raw), valid_statistic_rows=before,
              reference_failed_rows=before-qc.get('reference_valid_rows',0), source=str(source), source_sha256=sha256(source),
              n_min=float(frame.n.min()), n_max=float(frame.n.max()), n_median=float(frame.n.median()))
    save_json(root/'qc'/f'gwas_{trait}.json', qc)
    print(trait, qc, flush=True)


def fetch(root):
    pairs = pd.read_csv(root/'metadata/pairs.tsv', sep='\t')
    queries = pd.read_csv(root/'metadata/queries.tsv', sep='\t')
    for row in queries.itertuples(index=False):
        name = f'{row.locus}__{row.tissue}'
        target = root/'eqtl'/f'{name}.tsv.gz'
        report = root/'qc'/f'eqtl_{name}.json'
        if target.exists() and report.exists():
            continue
        genes = set(pairs.loc[pairs.locus.eq(row.locus),'gene_id'])
        cwd = root/'eqtl'
        # The source header is authoritative (imported GTEx files have an older
        # column layout than uniformly processed Catalogue datasets).
        # Imported GTEx has a plain, non-comment header, so tabix -H returns
        # nothing. Fetch only its first BGZF block and cache each tissue header.
        header_path = root/'metadata'/f'{row.tissue}.header.json'
        if not header_path.exists():
            compressed = subprocess.check_output(['curl','-fsSL','--retry','3','--max-time','120',
                '--max-filesize','1048576','--range','0-65535',row.url])
            header = zlib.decompressobj(31).decompress(compressed).decode().splitlines()[0].lstrip('#').split('\t')
            save_json(header_path,header)
            time.sleep(3)
        header = json.loads(header_path.read_text())
        gene_index = header.index('gene_id')
        rawpath = root/'eqtl'/f'{name}.raw.tsv.gz'
        errorpath = root/'logs'/f'tabix_{name}.err'
        scanned, retained = 0, 0
        with errorpath.open('w') as err, gzip.open(rawpath.with_suffix('.tmp.gz'),'wt') as out:
            out.write('\t'.join(header)+'\n')
            proc = subprocess.Popen(['timeout','3600',TABIX,row.url,f'{row.chrom}:{row.start}-{row.end}'],cwd=cwd,stdout=subprocess.PIPE,stderr=err,text=True)
            for line in proc.stdout:
                scanned += 1
                fields = line.rstrip('\n').split('\t')
                if len(fields) != len(header):
                    proc.kill()
                    raise ValueError(f'Unexpected column count in {name}')
                if fields[gene_index].split('.')[0] in genes:
                    out.write(line)
                    retained += 1
            if proc.wait() != 0:
                raise RuntimeError(f'tabix failed: {name}; see {errorpath}')
        rawpath.with_suffix('.tmp.gz').replace(rawpath)
        frame = pd.read_csv(rawpath,sep='\t').rename(columns={'chromosome':'chrom','position':'pos'})
        frame['gene_id'] = frame.gene_id.str.split('.').str[0]
        frame['n'] = pd.to_numeric(frame.an,errors='coerce') / 2
        for col in ['beta','se','maf','pos','chrom']:
            frame[col] = pd.to_numeric(frame[col],errors='coerce')
        valid = np.isfinite(frame[['beta','se','maf','n','pos','chrom']]).all(axis=1) & frame.se.gt(0) & frame.maf.gt(0) & frame.maf.le(.5) & frame.n.gt(2)
        frame = frame.loc[valid].copy()
        frame[['chrom','pos']] = frame[['chrom','pos']].astype(int)
        before = len(frame)
        frame,qc = normalize(frame,root,f'eqtl_{name}')
        frame.to_csv(target.with_suffix('.tmp.gz'),sep='\t',index=False)
        target.with_suffix('.tmp.gz').replace(target)
        qc.update(url=row.url,region=f'{row.chrom}:{row.start}-{row.end}',genes=sorted(genes),
                  scanned_rows=scanned,target_gene_rows=retained,valid_statistic_rows=before,
                  reference_failed_rows=before-qc.get('reference_valid_rows',0),raw_sha256=sha256(rawpath))
        save_json(report,qc)
        print(name, 'rows',len(frame),'genes',frame.gene_id.nunique(),flush=True)
        time.sleep(3)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['init','extract','fetch'])
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--trait',choices=TRAITS)
    a = p.parse_args()
    if a.stage == 'init': init(a.root)
    elif a.stage == 'extract': extract(a.root,a.trait)
    else: fetch(a.root)
