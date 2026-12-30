"""Freeze annotated HK1 endpoints and a common site basis before motif inference."""
import hashlib
import json
import shutil
from pathlib import Path
import numpy as np
import pandas as pd

B = Path('/__vartfbridge__/work/varTFBridge')
ROOT = B / 'hk1_motif_splice_20261109'
PREV = B / 'foodie_three_case_expression_ism_20261106'
SPLICE = B / 'two_case_splicing_20261109/predictions/rs187500777'
OLD = B / 'erythroid14_gwfm_missing_local_alphagenome_20260920'

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def merge(intervals):
    out=[]
    for lo,hi in sorted(set(map(tuple,intervals))):
        if out and lo<=out[-1][1]:out[-1][1]=max(out[-1][1],hi)
        else:out.append([lo,hi])
    return out

def prepare():
    inp=ROOT/'inputs';inp.mkdir(exist_ok=False)
    rec=json.loads((SPLICE/'receipt.json').read_text());assert rec['status']=='complete'
    source_manifest=json.loads((PREV/'inputs/manifest.json').read_text())
    for name in ['positions.tsv','tasks.json','endpoints.json','sequences.json']:
        assert sha(PREV/'inputs'/name)==source_manifest['files'][name]
        shutil.copyfile(PREV/'inputs'/name,inp/name)
    positions=pd.read_csv(inp/'positions.tsv',sep='\t').query("rsid=='rs187500777'")
    assert len(positions)==29 and positions.groupby('group').size().to_dict()=={'flank':20,'motif_span':9}
    assert 69315761 not in set(positions.pos0)
    positions.to_csv(inp/'hk1_positions.tsv',sep='\t',index=False)
    annotation=B/'two_case_splicing_20261109/reference/gencode49_three_genes.json'
    ann=json.loads(annotation.read_text());ann=[r for r in ann if r['gene_name']=='HK1']
    tids=['ENST00000298649.8','ENST00000359426.7']
    ex={tid:sorted({(r['start0'],r['end0']) for r in ann if r.get('transcript_id')==tid and r['feature']=='exon'}) for tid in tids}
    assert ex[tids[0]][0]==(69315784,69316014) and ex[tids[1]][0]==(69318846,69319010)
    shared=sorted(set(ex[tids[0]][1:])&set(ex[tids[1]][1:]))
    assert len(shared)>1
    original=json.loads((inp/'endpoints.json').read_text())
    union=next(x['intervals'] for x in original if x['rsid']=='rs187500777' and x['endpoint_id']=='RNA_SEQ:HK1')
    endpoints=[dict(id='alt_first_exon',intervals=[ex[tids[0]][0]],transcript=tids[0]),
               dict(id='mane_first_exon',intervals=[ex[tids[1]][0]],transcript=tids[1]),
               dict(id='shared_exon_union',intervals=merge(shared),transcript=';'.join(tids)),
               dict(id='HK1_gene_exon_union',intervals=union,transcript='GENCODE v49 gene exon union')]
    endpoints += [dict(id=f'shared_exon_{lo}_{hi}',intervals=[[lo,hi]],transcript=';'.join(tids)) for lo,hi in shared]
    (inp/'rna_endpoints.json').write_text(json.dumps(endpoints,indent=2)+'\n')
    # Union of the three original REF/ALT site bases, fixed for every mutant.
    sites=[set() for _ in range(4)]
    baseline_hash={}
    for shift in [-128,0,128]:
        f=SPLICE/f'shift_{shift:+d}.npz';p=np.load(f)
        baseline_hash[str(f)]=sha(f)
        for c in range(4):sites[c].update(int(x) for x in p['site_positions0'][c] if x>=0)
    width=max(map(len,sites));assert width<=512
    fixed=np.full((4,width),-1,dtype=np.int64)
    for c,vals in enumerate(sites):fixed[c,:len(vals)]=sorted(vals)
    np.save(inp/'site_positions0.npy',fixed)
    edges=json.loads((SPLICE/'annotated_junctions.json').read_text())
    edges=sorted({(e['start0'],e['end0']) for e in edges if e['gene']=='HK1' and e['strand']=='+'})
    (inp/'annotated_edges.json').write_text(json.dumps(edges)+'\n')
    tasks=[dict(task_id=i,**{k:v for k,v in task.items() if k!='task_id'},source_task_id=task['task_id']) for i,task in enumerate(json.loads((inp/'tasks.json').read_text())) if task['rsid']=='rs187500777']
    for i,task in enumerate(tasks):task['task_id']=i
    (inp/'hk1_tasks.json').write_text(json.dumps(tasks,indent=2)+'\n')
    m=dict(rsid='rs187500777',variant='10:69315762:A>G',cell='K562',context_bp=1048576,
           shifts=[-128,0,128],orientation='forward',positions=29,motif_positions=9,flank_positions=20,
           expected_mutants_per_task=87,tasks=6,expected_mutant_contexts=522,
           selection='all previously frozen motif-span and footprint-flank positions; not ranked by effect',
           caveat='Motif span is not uniformly informative core; right flank intersects alternative TSS and is not assumed neutral',
           route='direct AlphaGenome PyTorch; Chorus import fails with missing pysam; no shared environment modification',
           chorus_main_checked='7f0698e2631097dc835772f8c61723fa394e6948',chorus_latest_release_checked='v0.7.5',chorus_checked_date='2026-11-09',
           checkpoint_sha256=json.loads((OLD/'manifest.json').read_text())['checkpoint_sha256'],
           RNA_tracks=[119,120],usage_tracks=[139,140],junction_tracks=[139,140],classification=['donor+','acceptor+'],
           site_counts=list(map(len,sites)),site_basis='fixed union of original REF/ALT three shifts and annotation; no de novo site discovery under edits',
           conditional_shares='within fixed positive-strand HK1 donor<acceptor pairs; descriptive not experimental PSI',
           probability_tolerance=2**-8+1e-6,repeat_max_logdiff=2e-5,historical_usage_max_abs=1e-6,
           annotation_sha256=sha(annotation),baseline_hashes=baseline_hash,previous_expression_manifest_sha256=sha(PREV/'inputs/manifest.json'),
           original_QC_modified=False)
    m['files']={f.name:sha(f) for f in inp.iterdir() if f.is_file()}
    (inp/'manifest.json').write_text(json.dumps(m,indent=2)+'\n')
    print(json.dumps({'prepared':True,'site_width':width,'RNA_endpoints':len(endpoints),'tasks':len(tasks)}),flush=True)

if __name__=='__main__':prepare()
