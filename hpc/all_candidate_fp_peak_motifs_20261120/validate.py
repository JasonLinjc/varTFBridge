"""Verify example concordance, create compact evidence ledgers, preserve source-specific genetic QC."""
import csv
import gzip
import json
from pathlib import Path
from collections import defaultdict,Counter
base=Path(__file__).resolve().parent;root=base.parent;out=base/'collection'
def read(path):
    op=gzip.open if path.suffix=='.gz' else open
    with op(path,'rt') as f:yield from csv.DictReader(f,delimiter='\t')
def save(name,keys,data):
    op=gzip.open if name.endswith('.gz') else open
    with op(out/name,'wt') as f:
        w=csv.DictWriter(f,keys,delimiter='\t',lineterminator='\n',extrasaction='ignore')
        w.writeheader();w.writerows(data)
vs={x['id']:x for x in read(out/'variant_summary.tsv')}
led=list(read(out/'footprint_ledger.tsv.gz'))
assert len(vs)==len({x['id'] for x in led if not x['id'].endswith('_NA')})
assert len(led)==len({(x['id'],x['cell'],x['fp_start0'],x['fp_end0']) for x in led})
assert all(x['peak_count']=='NA' for x in led if x['chip_source']=='no_matched_panel')
source_fit=root/'foodie82_finemap_cells_20261120/collection/finemap_footprint_hits.tsv.gz'
fit=[]
for x in read(source_fit):
    k=x['variant_key'].replace(':','_').replace('>','_')
    assert k in vs
    fit.append(dict(id=k,**x))
assert len({x['id'] for x in fit})==984
save('atlas_original_genetic_qc.tsv.gz',list(fit[0]),fit)
high={x['id'] for x in fit if float(x['finemap_pip'])>=.5}
selected=defaultdict(list); idr_human=set(); idr_any=set(); seen=set()
for x in read(out/'matched_direct_alleles.tsv.gz'):
    if x['fully_inside_fp']!='True' or not x['NRDB_crossing'] or x['NRDB_crossing']!=x['uniform_crossing']:continue
    k=x['id'];assert k in vs
    x['rsid']=vs[k]['rsid'];x['cohort']=vs[k]['cohort'];x['atlas_any_original_PIP_ge05']=k in high
    selected[k].append(x)
    if x['chip_source']=='ENCODE_IDR':
        idr_any.add(k)
        if 'Homo sapiens' in x['profile_species'] or x['profile_species']=='human_TF_mapping':idr_human.add(k)
    seen.add(k)
assert seen=={k for k,r in vs.items() if r['two_bg_gain'] or r['two_bg_loss']}
evidence=[r for _,group in sorted(selected.items()) for r in group]
save('both_background_site_evidence.tsv.gz',list(evidence[0]),evidence)
shortlist=[]
for k,group in sorted(selected.items()):
    r=vs[k]
    shortlist.append(dict(id=k,rsid=r['rsid'],cohort=r['cohort'],TF_gain=r['two_bg_gain'],TF_loss=r['two_bg_loss'],
                          human_TF_matrix_and_IDR_peak=k in idr_human,atlas_any_original_PIP_ge05=k in high,
                          sources=r['sources']))
save('both_background_variants.tsv',list(shortlist[0]),shortlist)
# The original rs563995 audit scanned the same five matrices and supplied per-profile
# reference and ALT counts, in addition to the row-wise p-values at fixed motif sites.
casekeys={'19_43774629_G_A':'rs563995','19_43774627_T_G':'rs649540'}
tests=[x for x in read(out/'peak_profile_tests.tsv.gz') if x['id'] in casekeys and x['cell']=='K562' and x['TF'] in ['MAZ','CTCFL']]
old=list(read(base/'input/rs563995_peak_summary.tsv'))
for k,rs in casekeys.items():
    sub=[r for r in tests if r['id']==k]
    for r in old:
        q=next(x for x in sub if x['profile']==r['profile'] and x['file']==r['source_peak'])
        assert int(q['strict_REF_peak_hits'])==int(r['REF_strict_peak_sites']) and int(q['strict_ALT_peak_hits_SNV'])==int(r[rs+'_strict_peak_sites']),(r,q)
smalls=[r for r in read(out/'case_alleles.tsv.gz') if r['id'] in casekeys and r['cell']=='K562']
for k,profile,a,b,ref,alt,u_alt in [('19_43774629_G_A','CTCFL.H14CORE.0.P.B',43774621,43774637,6.09e-6,.000178,.000369),('19_43774627_T_G','MAZ.H14CORE.0.P.B',43774621,43774634,.000175,2.18e-7,8.79e-7)]:
    check=next(r for r in smalls if r['id']==k and r['profile']==profile and int(r['motif_start0'])==a and int(r['motif_end0'])==b)
    assert abs(float(check['ref_p'])/ref-1)<.001 and abs(float(check['alt_p'])/alt-1)<.001 and abs(float(check['uniform_alt_p'])/u_alt-1)<.001
nonheld=[x for x in led if x['id'] in vs]
s=json.loads((out/'counts.json').read_text())
s.update(human_profile_IDR_both_bg=len(idr_human),atlas_original_fit_rows=len(fit),
         atlas_ge05=len(high),atlas_ge05_bothbg=len(high&seen),case_control='10 REF/ALT peak-count comparisons and two allele-specific registers reproduced',
         cell_coverage=dict(Counter(x['chip_source'] for x in read(out/'cell_summary.tsv'))),
         SNVs=sum(len(k.split('_')[2])==len(k.split('_')[3])==1 for k in vs),
         any_strict_FP_spanning=len({x['id'] for x in nonheld if x['fp_direct']}),
         overlap_peak_IDR_variants=len({x['id'] for x in nonheld if x['chip_source']=='ENCODE_IDR' and int(x['peak_count'])>0}))
(out/'validation.json').write_text(json.dumps(s,indent=2)+'\n')
print(json.dumps(s))
