#!/usr/bin/env python3
"""Extract existing genetic measurements at the NFE2–HS2–HBG2 footprint."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import re
from collections import Counter
from pathlib import Path

FP = (5280748, 5280777)
CRE = (5280515, 5281015)


def read(path):
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rt') as f:
        yield from csv.DictReader(f, delimiter='\t')


def write(path, rows, fallback):
    fields = list(dict.fromkeys(k for row in rows for k in row)) or fallback
    with path.open('x') as f:
        w = csv.DictWriter(f, fields, delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''): h.update(block)
    return h.hexdigest()


def main(project, output):
    output.mkdir()
    atlas = project/'foodie82_finemap_cells_20261120/collection'
    b15 = project/'blood15_regenie_unified_ld_20261113'
    regions = [r for r in read(atlas/'source_region_qc.tsv.gz')
               if r['panel'] in {'blood29_bolt','erythroid14_regenie'}
               and r['chrom']=='11' and int(r['start'])<=FP[1] and int(r['end'])>FP[0]]
    bqc = {r['locus_id']:r for r in read(b15/'finemap_first_foodie_20261120_empty_gate_v2/collection/region_status.tsv')}
    for r in read(b15/'loci.tsv'):
        if r['chrom']!='11' or int(r['start'])>FP[1] or int(r['end'])<=FP[0]: continue
        q=bqc[r['locus_id']]
        regions.append(dict(r,panel='blood15_regenie',fit=str(b15/'traits'/r['trait']/'loci'/r['locus_id']),
                            screen_qc=q['finemap_screen_qc'],screen_reason=q['finemap_screen_qc'],prior_qc=''))
    assert len(regions)==31 and len({r['fit'] for r in regions})==31
    source_receipt=[]
    for path in [atlas/'source_region_qc.tsv.gz',atlas/'finemap_footprint_hits.tsv.gz',b15/'loci.tsv',
                 b15/'finemap_first_foodie_20261120_empty_gate_v2/collection/region_status.tsv']:
        source_receipt.append(dict(path=str(path),sha256=sha(path)))
    coverage=[]; near=[]; direct=[]
    for r in regions:
        d=Path(r['fit']); summary=d/'summary.tsv'
        raw=list(read(summary))
        assert len({x['rsid'] for x in raw})==len(raw)
        def potential_span(x, bounds):
            p=int(x['position'])-1
            return p<bounds[1] and p+max(len(x['allele1']),len(x['allele2']))>bounds[0]
        focus=[x for x in raw if potential_span(x,CRE)]
        exact=[x for x in raw if potential_span(x,FP)]
        ids={x['rsid'] for x in focus}
        with (d/'finemap/output.snp').open() as f:
            columns=next(f).split()
            fm={x['rsid']:x for x in (dict(zip(columns,line.split())) for line in f) if x['rsid'] in ids}
        susie_path=d/'susie/pip.tsv'
        su={x['rsid']:x for x in read(susie_path) if x['rsid'] in ids} if susie_path.is_file() else {}
        diag_path=d/'susie/diagnostics.tsv'
        diag={x['metric']:x['value'] for x in read(diag_path)} if diag_path.is_file() else {}
        ld_path=d/'ld.variant_qc.tsv'
        if not ld_path.is_file():
            lines=(d/'finemap/master').read_text().splitlines()
            info=dict(zip(lines[0].split(';'),lines[1].split(';')))
            ld_path=Path(info['ld']).resolve().parent/'ld.variant_qc.tsv'
        fq={x['rsid']:x for x in read(ld_path) if x['rsid'] in ids}
        log=(d/'finemap/output.log_sss').read_text()
        post={int(k):float(v) for k,v in re.findall(r'^\s*(\d+) -> ([\d.eE+\-]+)',log.split('Post-Pr(# of causal SNPs is k)')[-1],re.M)}
        cap=int(re.search(r'n-causal-snps\s+:\s*(\d+)',log)[1])
        cov=dict(panel=r['panel'],trait=r['trait'],locus_id=r['locus_id'],fit=str(d),
                 preserved_screen_qc=r['screen_qc'],preserved_screen_reason=r.get('screen_reason',''),
                 preserved_prior_qc=r.get('prior_qc',''),fitted_variants=len(raw),
                 footprint_records=len(exact),CRE_records=len(focus),
                 finemap_causal_cap=cap,finemap_posterior_at_cap=post.get(cap),
                 susie_converged=diag.get('converged','not_available'),susie_iterations=diag.get('iterations',''),
                 susie_rss_status=diag.get('rss_mismatch_status','not_available'),
                 summary_sha256=sha(summary),LD_variant_qc_path=str(ld_path))
        coverage.append(cov)
        for x in focus:
            q=fq.get(x['rsid'],{})
            af=float(q['ld_a1_frequency']) if q else None
            mac=round(49972*(1-float(q['missing_rate']))*min(af,1-af)) if q else None
            row=dict(cov,rsid=x['rsid'],position=x['position'],effect_allele=x['allele1'],other_allele=x['allele2'],
                     beta=x['beta'],se=x['se'],gwas_p=x['p'],N=x['n'],effect_allele_frequency=x['effect_allele_frequency'],
                     finemap_pip=fm.get(x['rsid'],{}).get('prob'),susie_pip=su.get(x['rsid'],{}).get('pip'),
                     LD_A1_frequency=af,LD_MAC=mac,
                     AF_absolute_difference=abs(float(x['effect_allele_frequency'])-af) if q else None,
                     original_FP_overlap=potential_span(x,FP),scope='CRE_context_separate_from_raw_footprint')
            near.append(row)
            if row['original_FP_overlap']:direct.append(row)
    bim=Path('/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr11_GEL.bim')
    ref_rows=[]
    with bim.open() as f:
        for line in f:
            x=line.split();p=int(x[3])
            if CRE[0]<p<=CRE[1]:
                ref_rows.append(dict(reference='UKB24986_native_hg38',rsid=x[1],position=p,A1=x[4],A2=x[5],
                                     raw_FP_anchor_overlap=FP[0]<p<=FP[1],CRE_anchor_overlap=True))
    gctb=Path('/__vartfbridge__/work/GCTB/hg38_13M_eigen_coordinate_view_20260902/snp.info')
    with gctb.open() as f:
        columns=next(f).rstrip().split('\t')
        for line in f:
            if not line.startswith('11\t'):continue
            x=dict(zip(columns,line.rstrip().split('\t')));p=int(x['PhysPos'])
            if CRE[0]<p<=CRE[1]:
                ref_rows.append(dict(reference='UKB10K_GCTB_hg38_coordinate_view',rsid=x['ID'],position=p,A1=x['A1'],A2=x['A2'],
                                     raw_FP_anchor_overlap=FP[0]<p<=FP[1],CRE_anchor_overlap=True))
    hits=[x for x in read(atlas/'finemap_footprint_hits.tsv.gz')
          if x['chrom']=='chr11' and FP[0]<int(x['position'])<=FP[1]]
    assert not direct and not hits and not any(x['raw_FP_anchor_overlap'] for x in ref_rows)
    write(output/'region_coverage.tsv',coverage,['panel','trait','fit'])
    write(output/'CRE_context_variants.tsv',near,['panel','trait','rsid','position','finemap_pip','susie_pip'])
    write(output/'raw_footprint_variants.tsv',direct,['panel','trait','rsid','position','finemap_pip','susie_pip'])
    write(output/'reference_CRE_records.tsv',ref_rows,['reference','rsid','position'])
    summary=dict(date='2026-11-27',cell='K562',TF='NFE2',gene='HBG2',footprint_id='K562_fp_0032006',
                 assembly='hg38',footprint_BED=list(FP),footprint_1based=[FP[0]+1,FP[1]],CRE_BED=list(CRE),
                 evaluated_blood_fits=len(regions),regions_by_panel=dict(Counter(r['panel'] for r in regions)),
                 directly_overlapping_fitted_variant_records=len(direct),atlas_passed_FINEMAP_hits=len(hits),
                 nearby_CRE_variant_records=len(near),nearby_CRE_rsids=sorted({x['rsid'] for x in near}),
                 UKB25K_FP_SNPs=sum(x['raw_FP_anchor_overlap'] for x in ref_rows if x['reference']=='UKB24986_native_hg38'),
                 GCTB_UKB10K_FP_SNPs=sum(x['raw_FP_anchor_overlap'] for x in ref_rows if x['reference']=='UKB10K_GCTB_hg38_coordinate_view'),
                 conclusion='No QC-supported high-PIP blood variant can be assigned to this raw footprint from the inspected existing fits; this is absent genetic measurement at the footprint, not PIP=0.',
                 PIP_candidate_threshold=.1,PIP_high_threshold=.9,new_fits=0,new_predictions=0,old_results_or_QC_overwritten=False)
    for x in source_receipt:assert sha(Path(x['path']))==x['sha256']
    (output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (output/'sources.json').write_text(json.dumps(dict(preserved_files=source_receipt,reference_files=[
        dict(path=str(p),bytes=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns,full_file_sha256_not_computed=True) for p in [bim,gctb]]),indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();main(a.project,a.output)
