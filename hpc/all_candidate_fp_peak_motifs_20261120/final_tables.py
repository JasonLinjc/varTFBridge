"""Attach original file summit offsets, source-specific QC rows and variant–cell evidence summaries."""
import csv
import gzip
import json
from collections import defaultdict,Counter
from pathlib import Path
base=Path(__file__).resolve().parent;out=base/'collection';root=base.parent
def rows(p):
    op=gzip.open if p.suffix=='.gz' else open
    with op(p,'rt') as f:yield from csv.DictReader(f,delimiter='\t')
def save(n,rr):
    it=iter(rr);r=next(it)
    op=gzip.open if n.endswith('.gz') else open
    with op(out/n,'wt') as f:
        w=csv.DictWriter(f,list(r),delimiter='\t',lineterminator='\n');w.writeheader();w.writerow(r);w.writerows(it)
sums={(x['file'],x['chrom'],x['start0'],x['end0']):x for x in rows(base/'input/summits.tsv.gz')}
def dist(s,e,p):return max(s-p,p-e+1,0)
def with_peak(path):
    for r in rows(path):
        k=(r['file'],'chr'+r['id'].split('_')[0],r['peak_start0'],r['peak_end0'])
        x=sums.get(k,{})
        r['summit0']=x.get('summit0','')
        r['summit_status']=x.get('status','not_in_legacy_track')
        r['motif_to_summit_bp']=dist(int(r['motif_start0']),int(r['motif_end0']),int(r['summit0'])) if r['summit0'] else ''
        yield r
save('direct_motifs_with_summits.tsv.gz',with_peak(out/'matched_direct_alleles.tsv.gz'))
save('both_background_with_summits.tsv.gz',with_peak(out/'both_background_site_evidence.tsv.gz'))
vs={r['id']:r for r in rows(out/'variant_summary.tsv')}
for src,name in [(root/'cs210_perturbseq_joint_20261105/evidence/all14_genetic_screen_overlay.tsv.gz','core210'),(root.parent/'finemap_candidate_priority_20261010/results/all_selected_trait_evidence.tsv.gz','priority481')]:
    save(name+'_source_qc.tsv.gz',(r for r in rows(src) if r['variant_key'].replace(':','_').replace('>','_') in vs))
ref=rows(out/'footprint_ledger.tsv.gz')
held=[];classes=defaultdict(set);counts=Counter()
for r in ref:
    k=r['id']
    if k.endswith('_NA'):
        held.append(r);continue
    counts[r['status']]+=1;classes[r['status']].add(k)
save('held_reference_footprints.tsv.gz',held)
checks=json.loads((out/'validation.json').read_text())
checks['summit_inventory']=dict(Counter(x['status'] for x in sums.values()))
checks['record_status_counts']=dict(counts)
checks['cohort_overlap_atlas_and_core210']=sum('all984.tsv' in r['sources'] and 'all_210_evidence.tsv' in r['sources'] for r in vs.values())
checks['core210_and_atlas_both_bg_overlap']=sum('all984.tsv' in r['sources'] and 'all_210_evidence.tsv' in r['sources'] and bool(r['two_bg_gain'] or r['two_bg_loss']) for r in vs.values())
checks['per_cell_status_NA']='Cell-level occupancy fields are unassessed when chip_source=no_matched_panel.'
(out/'validation.json').write_text(json.dumps(checks,indent=2)+'\n')
# Indels can change the alignment. Compare the presence of any strict direct match
# per allele inside the same footprint, profile and covering peak, separately from SNVs.
indels={k for k in vs if len(k.split('_')[2])!=len(k.split('_')[3])}
ikeys='id cell fp_start0 fp_end0 TF profile file peak_start0 peak_end0 chip_source'.split()
profile_hits=defaultdict(lambda:defaultdict(list))
for r in rows(out/'matched_direct_alleles.tsv.gz'):
    if r['id'] not in indels or r['fully_inside_fp']!='True':continue
    g=profile_hits[tuple(r[k] for k in ikeys)]
    for f in ('ref_p','alt_p','uniform_ref_p','uniform_alt_p'):
        if r[f]:g[f].append(float(r[f]))
indel_event=defaultdict(set);outrows=[]
for kk,pp in sorted(profile_hits.items()):
    rec=dict(zip(ikeys,kk));dirs=[]
    for prefix in ['','uniform_']:
        rr=any(p<=1e-5 for p in pp[prefix+'ref_p']);aa=any(p<=1e-5 for p in pp[prefix+'alt_p'])
        state='gain' if aa and not rr else 'loss' if rr and not aa else 'both' if rr else 'neither'
        rec[prefix+'REF_strict']=rr;rec[prefix+'ALT_strict']=aa;rec[prefix+'interval_result']=state;dirs.append(state)
    if dirs[0]==dirs[1] and dirs[0] in ['gain','loss']:indel_event[kk[0]].add(kk[1]+'/'+kk[4]+'/'+dirs[0])
    outrows.append(rec)
if outrows:save('indel_profile_evidence.tsv.gz',outrows)
save('indel_variants.tsv',(dict(id=k,rsid=vs[k]['rsid'],cells=vs[k]['cells'],matched_inside_NRDB=vs[k]['matched_peak_direct'],
                               interval_event_both_backgrounds=';'.join(sorted(indel_event[k]))) for k in sorted(indels)))
checks.update(indels=len(indels),indels_with_bothbg_interval_event=sum(bool(v) for v in indel_event.values()),indels_with_matched_direct_NRDB=sum(bool(vs[k]['matched_peak_direct']) for k in indels))
(out/'validation.json').write_text(json.dumps(checks,indent=2)+'\n')
exact_edges=defaultdict(set)
for r in rows(out/'both_background_with_summits.tsv.gz'):
    if r['chip_source']=='ENCODE_IDR' and ('Homo sapiens' in r['profile_species'] or r['profile_species']=='human_TF_mapping'):
        exact_edges[r['id'],r['cell']].add(r['TF']+'/'+r['NRDB_crossing'])
records=[]
for r in rows(root/'foodie82_finemap_cells_20261120/collection/priority_cell_hits.tsv.gz'):
    k=r['variant_key'].replace(':','_').replace('>','_')
    edges=exact_edges.get((k,r['cell']))
    if edges and float(r['finemap_pip'])>=.5:
        records.append(dict(id=k,TF_motif_direction=';'.join(sorted(edges)),**r))
save('high_PIP_priority_cell.tsv',records)
checks['same_trait_priority_cell_ge05']=len({r['id'] for r in records})
checks['same_trait_priority_cell_ge05_fit_rows']=len(records)
(out/'validation.json').write_text(json.dumps(checks,indent=2)+'\n')
