"""Freeze expression ISM positions from motif spans, not previous AI effects."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
import time

import pandas as pd
from pyfaidx import Fasta

B = Path('/__vartfbridge__/work/varTFBridge')
SOURCE = B/'foodie_three_case_ism_20261106'
OLD = B/'erythroid14_gwfm_missing_local_alphagenome_20260920'
sys.path.insert(0, str(OLD))
import predict_significant_local as old


def read(path):
    return json.loads(path.read_text())


def main(root):
    inputs = root/'inputs'
    inputs.mkdir(parents=True, exist_ok=False)
    assert read(SOURCE/'collected/VALIDATION.json')['status']=='complete'
    source_manifest=read(SOURCE/'inputs/manifest.json')
    for name, digest in source_manifest['files'].items():
        assert old.sha(SOURCE/'inputs'/name)==digest, name
    for name in ['cases.json','endpoints.json','expression_tracks.json','motifs.tsv',
                 're2g_links.tsv','transcripts.tsv','gencode49_transcripts.tsv']:
        shutil.copyfile(SOURCE/'inputs'/name,inputs/name)
    cases=read(inputs/'cases.json')
    motifs=pd.read_csv(inputs/'motifs.tsv',sep='\t')
    # Full annotated spans, including composite/competing motifs. These are not
    # claimed to be PWM-information-defined core columns.
    targets={'rs10133795':['GATA1','TAL1::GATA1'],
             'rs144204502':['E2F8','TFDP1'],
             'rs187500777':['JUN','FOS::JUN','MAFK']}
    fasta=Fasta(old.FASTA,as_raw=True,sequence_always_upper=True,rebuild=False)
    positions=[]; tasks=[]; sequences=[]
    for ci,case in enumerate(cases):
        hits=motifs[motifs.rsid.eq(case['rsid']) & motifs.TF.isin(targets[case['rsid']])
                    & motifs.complete_in_fp.astype(str).str.lower().eq('true')]
        assert set(hits.TF)==set(targets[case['rsid']])
        focal=case['pos']-1
        core=set()
        for h in hits.itertuples():
            assert case['fp_start0']<=h.start0<h.end0<=case['fp_end0']
            core.update(range(int(h.start0),int(h.end0)))
        assert focal in core
        core.remove(focal)
        left=set(range(case['fp_start0']-10,case['fp_start0']))
        right=set(range(case['fp_end0'],case['fp_end0']+10))
        assert not core.intersection(left|right)
        for pos0 in sorted(core|left|right):
            base=fasta[case['chrom']][pos0:pos0+1]
            assert base in 'ACGT'
            memberships=sorted(set(h.TF for h in hits.itertuples() if h.start0<=pos0<h.end0))
            positions.append(dict(rsid=case['rsid'],chrom=case['chrom'],pos0=pos0,
                                  reference_base=base,
                                  group='motif_span' if pos0 in core else 'flank',
                                  side='motif' if pos0 in core else ('left' if pos0 in left else 'right'),
                                  motif_TFs=';'.join(memberships),
                                  motif_ids=';'.join(sorted(set(h.motif_id for h in hits.itertuples() if h.start0<=pos0<h.end0)))))
        for shift in [-128,0,128]:
            start=old.interval_start(case['pos'])+shift
            seq=old.padded_sequence(fasta,case['chrom'],start)
            assert seq[focal-start]==case['ref']
            alt=seq[:focal-start]+case['alt']+seq[focal-start+1:]
            for bg,sequence in [('REF',seq),('ALT',alt)]:
                task_id=len(tasks)
                tasks.append(dict(task_id=task_id,case_index=ci,rsid=case['rsid'],
                                  shift=shift,background=bg,positions=len(core|left|right),
                                  expected_mutants=3*len(core|left|right)))
                sequences.append(dict(task_id=task_id,input_start0=start,
                                      sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest()))
    pd.DataFrame(positions).to_csv(inputs/'positions.tsv',sep='\t',index=False)
    (inputs/'tasks.json').write_text(json.dumps(tasks,indent=2)+'\n')
    (inputs/'sequences.json').write_text(json.dumps(sequences,indent=2)+'\n')
    historical=[SOURCE/'collected/VALIDATION.json',SOURCE/'inputs/manifest.json',
                B/'foodie210_gpn_alphagenome_20261106/release/all210_preserved_evidence_overlay.tsv']
    for ci in range(3):
        historical.extend([SOURCE/'expression'/str(ci)/'expression.tsv.gz',
                           SOURCE/'expression'/str(ci)/'receipt.json'])
    manifest=dict(created_unix=time.time(),route='direct AlphaGenome PyTorch, not Chorus',
                  chorus_main_checked='7f0698e2631097dc835772f8c61723fa394e6948',
                  chorus_release_checked='v0.7.5',chorus_unavailable_reason='Pinned source import fails: no compatible pysam in AlphaGenome Python 3.12 environment',
                  motifs=targets,selection='all non-focal bases in frozen motif-span unions, plus all 10-bp left/right footprint flanks; no prior AI-effect ranking',
                  positions=len(positions),tasks=len(tasks),expected_mutant_contexts=sum(t['expected_mutants'] for t in tasks),
                  shifts=[-128,0,128],orientation='forward',context_bp=old.LENGTH,
                  score='log2(1+mutant_sum)-log2(1+own_background_sum)',
                  interaction='ALT-background mutation effect minus REF-background mutation effect; equivalently edited focal ALT-REF contrast minus original contrast',
                  controls='per-task duplicate baseline; reciprocal focal swap; two non-focal identity edits, motif and flank; historical baseline comparison',
                  missing_rule='full interval coverage required; NA preserved',
                  historical_sources={str(p):old.sha(p) for p in historical},
                  files={p.name:old.sha(p) for p in inputs.iterdir() if p.is_file()})
    assert manifest['positions']==94 and manifest['expected_mutant_contexts']==1692 and len(tasks)==18
    (inputs/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({k:manifest[k] for k in ['positions','tasks','expected_mutant_contexts']}))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True)
    main(p.parse_args().root)
