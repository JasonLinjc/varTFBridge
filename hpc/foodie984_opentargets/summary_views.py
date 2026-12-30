"""Small per-trait and manuscript-case review tables. Preserve all source loci."""
from collections import Counter
from collect import tsv, rows, D, COL, join
from pathlib import Path
import gzip, csv, json
from collections import defaultdict

def views(dest):
    vals=rows(dest/'all984.tsv'); vt=rows(dest/'trait_variant_summary.tsv')
    high=rows(dest/'high_PIP_network_examples.tsv'); overview=rows(COL/'trait_overview.tsv')
    roster=defaultdict(set)
    for x in rows(COL/'priority_variant_summary.tsv'):
        roster[x['trait']].add(x['variant_key'].replace(':','_').replace('>','_'))
    panel={v for xs in roster.values() for v in xs}
    assert len(panel)==171
    priority=[r for r in vals if r['id'] in panel]
    tsv(dest/'priority171.tsv',priority)
    alltraits=[]; scope=defaultdict(list)
    for r in vt:scope[r['trait']].append(r)
    for t in overview:
        name=t['trait']; z=scope[name]
        alltraits.append(dict(trait=name,region_records_pass=t['passing_region_records'],all_cell_variants=len(z),
            priority_cell_variants=len(roster[name]),OT_exact_found=sum(r['lookup_status']!='exact_key_not_found' for r in z),
            same_trait_variants=sum(int(r['same_trait_CS'])>0 for r in z),joint_gene_variants=sum(bool(r['joint_genes']) for r in z),
            priority_matched_lineage_variants=sum(bool(r['same_gene_in_matching_lineage']) for r in z),
            two_high_PIPs_and_lineage=sum(bool(r['high_PIP_both_and_lineage_genes']) for r in z)))
    tsv(dest/'trait_coverage_82.tsv',alltraits)
    # Detailed same-study locus evidence for the five frozen cases plus lipid anchors.
    cases={'rs12740374','rs13066793','rs34651','rs10133795','rs144204502','rs529511141','rs187500777'}
    chosen={r['id'] for r in vals if r['rsid'] in cases}
    records=[]
    with gzip.open(dest/'matched_GWAS_memberships.tsv.gz','rt') as f:
        by=defaultdict(list)
        for r in csv.DictReader(f,delimiter='\t'):
            if r['id'] in chosen:by[r['id'],r['trait']].append(r)
    with gzip.open(dest/'same_signal_same_gene.tsv.gz','rt') as f:
        genes=defaultdict(set); tissue=defaultdict(set)
        for g in csv.DictReader(f,delimiter='\t'):
            if g['id'] in chosen:
                genes[g['signal']].add(g['gene'])
                if 'liver' in g['biosample'].lower():tissue[g['signal']].add(g['gene'])
    for r in vt:
        if r['id'] not in chosen:continue
        for method in ('SuSiE','PICS'):
            sub=[x for x in by[r['id'],r['trait']] if ((method=='SuSiE' and 'susie' in x['method'].lower()) or x['method']==method) and x['OT_PIP']]
            b=max(sub,key=lambda x:float(x['OT_PIP']),default={})
            records.append(dict(id=r['id'],rsid=r['rsid'],trait=r['trait'],method=method,source=r['panel_locus_PIP'],memberships=len(sub),
                highest_OT_PIP=b.get('OT_PIP'),at_signal=b.get('signal'),study=b.get('OT_study'),
                same_signal_L2G_H4_genes=join(genes[b.get('signal')]),same_signal_liver_genes=join(tissue[b.get('signal')]),
                GWAS_QC=b.get('GWAS_QC'),locus_QC=b.get('locus_QC'),cohorts=b.get('cohorts')))
    tsv(dest/'case_study_comparisons.tsv',records)
    counts=dict(priority=len(panel),in_priority_trait_OT=sum(any(r['id']==v and int(r['same_trait_CS']) and v in roster[r['trait']] for r in vt) for v in panel),
        in_priority_trait_joint=len({r['id'] for r in vt if r['joint_genes'] and r['id'] in roster[r['trait']]}),
        exact_alias_fallback=len(json.loads((D/'fallback_rsids.json').read_text())),
        fallback_other_keys=sum(bool(x['results']['total']) for x in json.loads((D/'fallback_rsids.json').read_text())),
        top_network_example_rows=len(high))
    print(json.dumps(counts))
    (dest/'priority_counts.json').write_text(json.dumps(counts,indent=2)+'\n')

if __name__=='__main__':
    views(D/'collection')
