"""Assemble per-trait and per-variant views without imposing a motif filter on genetics."""
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

repo=Path(__file__).resolve().parents[2]
d=repo/'reports/high_pip_motif_audit_20261120'
def read(f):return list(csv.DictReader(f.open(),delimiter='\t'))
def save(name,rows):
    with (d/name).open('w') as f:
        w=csv.DictWriter(f,rows[0],delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def join(x):return ';'.join(sorted({y for y in x if y}))
def multi(rows, keys):
    result=defaultdict(list)
    for r in rows:result[tuple(r[k] for k in keys)].append(r)
    return result
def labels(s):return set(filter(None,s.split(';')))
sites=read(d/'site_scores.tsv')
sc=multi(sites,['id','cell'])
assert all(len(vals)==1 for vals in sc.values())
all_cells=multi(sites,['id'])
peak=multi(read(d/'chip_peaks.tsv'),['id','cell'])
link=multi(read(d/'direct_links.tsv'),['id','cell'])
coding={r['id']:r for r in read(d/'transcript_scope.tsv')}
fitrows=read(d/'original_fits.tsv')
for fit in fitrows:fit['id']=fit['variant_key'].replace(':','_').replace('>','_')
fitindex=multi(fitrows,['id','trait'])
ot_genes=multi(read(d/'OT_gene_ids.tsv'),['id','trait'])
ot=read(repo/'reports/foodie984_opentargets_20261120/trait_variant_summary.tsv')
traits=[]
for r in ot:
    v=r['id']
    pip=max(float(s.rsplit('/',1)[-1]) for s in r['panel_locus_PIP'].split(' | '))
    if pip<.5:continue
    fits=fitindex[v,r['trait']]
    assert max(float(q['finemap_pip']) for q in fits)==pip
    all_s=all_cells[v,]
    global_status='raw_effect' if any(x['status']=='raw_effect' for x in all_s) else 'boundary_only' if any(x['status']=='boundary_only' for x in all_s) else 'no_strict_effect'
    for cell in sorted(labels(r['cells'])):
        s=sc[v,cell][0]; pk=peak[v,cell];lk=link[v,cell]
        gen=coding[v]; cds=join([gen['CDS'],gen['start_codon'],gen['stop_codon']])
        measured=cell in ('K562','GM12878','HepG2')
        traits.append(dict(rsid=r['rsid'],id=v,trait=r['trait'],cell=cell,priority_cell=cell in labels(r['priority_cells']),
            FINEMAP_max_PIP=pip,frozen_candidate_qc=join(q['frozen_candidate_qc'] for q in fits),prior_qc=join(q['prior_qc'] for q in fits),panel_locus_PIP=r['panel_locus_PIP'],global_status=global_status,cell_status=s['status'],
            raw_REF_motif_profiles=s['raw_REF_motif_profiles'],raw_SNP_spanning_profiles_either_allele=s['raw_SNP_spanning_profiles_either_allele'],
            raw_effect_TFs=s['raw_effect_TFs'],boundary_effect_TFs=s['boundary_effect_TFs'],footprint_start0=s['start0'],footprint_end0=s['end0'],
            GENCODE_CDS_or_start_stop_genes=cds,GENCODE_UTR_genes=gen['UTR'],OT_consequence=r['OT_most_severe'],
            chip_status=('peak_over_SNP' if pk else 'no_overlap_in_snapshot') if measured else 'not_assessed',
            chip_TFs=join(x['TF'] for x in pk),direct_rE2G_genes=join(x['gene'] for x in lk),
            rE2G_status=('linked' if lk else 'no_direct_link') if measured else 'not_assessed',
            same_trait_OT_joint_genes=r['joint_genes'],shared_rE2G_OT_genes=join(x['gene'] for x in ot_genes[v,r['trait']] if x['gene_id'] in {y['gene_id'].split('.')[0] for y in lk}),
            individual_evidence_note=('HOCOMOCO_v9_ZNF219_boundary_prediction_and_tagged_ChIP_peak' if r['rsid']=='rs3176334' and cell=='HepG2' else '')))
traits.sort(key=lambda r:(-r['FINEMAP_max_PIP'],r['id'],r['trait'],r['cell']))
save('all_trait_cell_rows.tsv',traits)
hold=[r for r in traits if r['cell_status']!='raw_effect']
save('no_raw_effect_trait_cell.tsv',hold)
vs=[]
for (v,),rs in multi(traits,['id']).items():
    first=rs[0]
    vs.append(dict(rsid=first['rsid'],id=v,max_FINEMAP_PIP=first['FINEMAP_max_PIP'],trait_at_max=join(r['trait'] for r in rs if r['FINEMAP_max_PIP']==first['FINEMAP_max_PIP']),
        frozen_candidate_qc_across_traits=join(r['frozen_candidate_qc'] for r in rs),all_high_PIP_traits=join(r['trait'] for r in rs),global_status=first['global_status'],
        raw_effect_cells=join(r['cell'] for r in rs if r['cell_status']=='raw_effect'),
        boundary_only_cells=join(r['cell'] for r in rs if r['cell_status']=='boundary_only'),
        no_strict_effect_cells=join(r['cell'] for r in rs if r['cell_status']=='no_strict_effect'),
        any_raw_REF_profile=any(int(r['raw_REF_motif_profiles']) for r in rs),
        any_strong_SNP_spanning_profile_raw=any(int(r['raw_SNP_spanning_profiles_either_allele']) for r in rs),
        priority_cells_without_raw_effect=join(r['cell'] for r in rs if r['priority_cell'] and r['cell_status']!='raw_effect'),
        chip_cells_without_raw_effect=join(r['cell'] for r in rs if r['chip_status']=='peak_over_SNP' and r['cell_status']!='raw_effect'),
        CDS_or_start_stop_genes=first['GENCODE_CDS_or_start_stop_genes'],UTR_genes=first['GENCODE_UTR_genes'],OT_consequence=first['OT_consequence']))
save('all_high_PIP_variants.tsv',vs)
neg=[v for v in vs if v['global_status']=='no_strict_effect']
save('no_strict_effect_variants.tsv',neg)
save('no_reference_motif_and_no_strict_effect.tsv',[r for r in neg if not r['any_raw_REF_profile']])
save('noncoding_priority_cell_ChIP.tsv',[r for r in traits if r['global_status']=='no_strict_effect' and r['priority_cell'] and r['chip_status']=='peak_over_SNP' and not r['GENCODE_CDS_or_start_stop_genes']])
save('boundary_only_variants.tsv',[v for v in vs if v['global_status']=='boundary_only'])
summary=dict(high=len(vs),traits=len({x['trait'] for x in traits}),variant_traits=len({(x['id'],x['trait']) for x in traits}),site_counts=Counter(x['status'] for x in sites),
             variant_counts=Counter(x['global_status'] for x in vs),neg_ge09=sum(r['max_FINEMAP_PIP']>=.9 for r in neg),
             neg_cds=sum(bool(r['CDS_or_start_stop_genes']) for r in neg),neg_no_spanning=sum(not r['any_strong_SNP_spanning_profile_raw'] for r in neg),
             neg_no_reference_profile=sum(not r['any_raw_REF_profile'] for r in neg),
             neg_priority_chip_noncoding=len({r['id'] for r in traits if r['global_status']=='no_strict_effect' and r['priority_cell'] and r['chip_status']=='peak_over_SNP' and not r['GENCODE_CDS_or_start_stop_genes']}))
(d/'counts.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary))
