#!/usr/bin/env python3
"""Trace three GCTB gaps and the existing MCH oversized FINEMAP recovery."""
import argparse
import json
from pathlib import Path

import pandas as pd

from assess_mch_cre_ld_feasibility import read, save, sha, write_json

SHARE=Path('/__vartfbridge__/work')
GWFM=SHARE/'erythroid14_regenie_gwfm_hg38_20260915/traits/MCH'
TARGETS={'rs540546444':('1',31745251,'T','C'), 'rs538124710':('9',121334153,'T','C'),
         'rs16943067':('16',87587853,'T','C')}


def main(out):
    out.mkdir(parents=True,exist_ok=False)
    inputs={}
    def track(p):inputs[str(p)]=sha(p);return p
    positions={pos for _,pos,_,_ in TARGETS.values()}
    orientation=GWFM/'qc/reference_orientation.tsv.gz'
    matches=[];n=0
    for d in read(orientation,dtype={'Chrom':str},chunksize=250000):
        n+=len(d)
        matches.append(d.loc[d.PhysPos.isin(positions)])
    orientation_matches=pd.concat(matches,ignore_index=True)
    track(orientation)
    forward=GWFM/'results/MCH_hg38.forward.snpRes.gz'
    matches=[];nforward=0
    for d in read(forward,dtype={'Chrom':str},chunksize=250000):
        nforward+=len(d);matches.append(d.loc[d.Position.isin(positions)])
    forward_matches=pd.concat(matches,ignore_index=True)
    track(forward)
    assert n==13065104 and nforward==13054506
    save(orientation_matches,out/'gctb_reference_position_matches.tsv')
    save(forward_matches,out/'gctb_forward_position_matches.tsv')
    rows=[]
    for rsid,(chrom,pos,ref,alt) in TARGETS.items():
        r=orientation_matches.loc[orientation_matches.Chrom.eq(chrom)&orientation_matches.PhysPos.eq(pos)]
        f=forward_matches.loc[forward_matches.Chrom.eq(chrom)&forward_matches.Position.eq(pos)]
        alleles=f.apply(lambda x:set([x.A1,x.A2])==set([ref,alt]),axis=1) if len(f) else pd.Series(dtype=bool)
        rows.append(dict(rsid=rsid,chrom=chrom,pos=pos,ref=ref,alt=alt,
            reference_coordinate_records=len(r),forward_coordinate_records=len(f),
            forward_exact_allele_records=int(alleles.sum()),
            conclusion='absent_at_requested_coordinate_in_current_GWFM_reference_and_export' if not len(r) and not len(f)
                else 'coordinate_or_allele_review_required',pip_backfilled=False))
    save(pd.DataFrame(rows),out/'gctb_gap_review.tsv')
    reference_review=json.loads(track(GWFM/'qc/reference_audit.json').read_text())
    task_path=SHARE/'oversized_finemap_only_20260929/all_tasks.json'
    tasks=json.loads(track(task_path).read_text())
    task=next(t for t in tasks if t['trait']=='MCH')
    locus=Path(task['root'])/'loci'/task['locus_id']
    snp=locus/'finemap/output.snp'
    d=pd.read_csv(snp,sep=r'\s+')
    match=d.loc[d.rsid.eq('rs149053842')].copy()
    assert len(match)==1
    save(match,out/'finemap_rs149053842_recovered_record.tsv')
    track(snp)
    log=locus/'finemap/output.log_sss'
    log_text=track(log).read_text()
    (out/'finemap_recovered_log.txt').write_text(log_text)
    cred=sorted((locus/'finemap').glob('output.cred*'))
    for p in cred:track(p)
    panel=SHARE/'finemap_gctb_foodie_ai_20261010/panel/traits/MCH'
    lqc=read(track(panel/'locus_qc.tsv'))
    q=lqc.loc[lqc.locus_id.eq(task['locus_id'])]
    save(q,out/'existing_panel_locus_qc.tsv')
    success=locus/'finemap/success'
    track(success)
    write_json(out/'recovery_review.json',dict(locus=str(locus),execution_success=success.exists(),
        recovered_variant_rows=len(d),sum_pip=float(d.prob.sum()),control_pip=float(match.prob.iloc[0]),
        credible_set_files=[p.name for p in cred],
        saturated_panel_screen=q.kmax10_saturation_screen.astype(str).tolist(),
        interpretation='This FINEMAP-only recovery finished execution. Completion does not clear saturation/search-QC flags; no PIP or QC promotion.',
        original_flags_retained=True,gctb_reference_audit=reference_review))
    assert all(sha(p)==value for p,value in inputs.items())
    write_json(out/'COMPLETE.json',dict(inputs=inputs,script_sha256=sha(__file__),
        outputs={p.name:sha(p) for p in out.iterdir() if p.is_file()},original_inputs_unchanged=True))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True)
    main(p.parse_args().out)
