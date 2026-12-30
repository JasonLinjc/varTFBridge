"""Add OT GWAS memberships for the six strict cross-trait candidate variants."""
import csv
import json
import re
import query_mrv_cs_open_targets as ot

PATTERNS = {
    'MRV': r'^mean reticulocyte volume',
    'MSCV': r'^mean (sphered cell|spheric corpuscular) volume',
    'HLDRC': r'^high light scatter reticulocyte count',
    'HLSRP': r'^high light scatter reticulocyte percentage',
    'MCH': r'^mean (corpuscular|cell) (haemoglobin|hemoglobin)( \(|$)',
    'RBC': r'^(red blood cell(?: \(erythrocyte\)| erythrocyte)?|erythrocyte) count',
    'RC': r'^reticulocyte count',
    'RP': r'^reticulocyte (percentage|fraction of red cells)',
}


def main():
    folder = ot.OUT.parent
    with (folder/'strict_member_ids.tsv').open() as f:
        scope = list(csv.DictReader(f, delimiter='\t'))
    ot.IDS.update({r['rsid']:r['key'].replace(':','_').replace('>','_') for r in scope})
    wanted = {r['rsid'] for r in scope}
    records = json.loads((ot.OUT/'gwas_memberships.json').read_text())
    matches = []
    for rs in sorted(wanted-{'rs10133795'}):
        page=0
        data=[]
        while True:
            raw=ot.OUT/f'{rs}_page{page}.json'
            if not raw.exists():
                ot.call(f'{rs}_page{page}',ot.q1,dict(id=ot.IDS[rs],page=page))
            obj=json.loads(raw.read_text())['data']['variant']
            assert obj['id']==ot.IDS[rs] and rs in obj['rsIds']
            group=obj['credibleSets']
            data.extend(group['rows'])
            if len(data)>=group['count']:break
            assert group['rows']
            page+=1
        for x in data:
            study = x['study']
            records.append(dict(rsid=rs, study_locus=x['studyLocusId'], trait=study['traitFromSource'],
                study=study['id'], cohorts=study['cohorts'], method=x['finemappingMethod'],
                qc=x['qualityControls'], OT_PIP=next((r['posteriorProbability'] for r in x['locus']['rows']),None),
                n=study['nSamples'], L2G=x['l2GPredictions']['rows']))
    for row in scope:
        rs, trait = row['rsid'],row['trait']
        found = [x for x in records if x['rsid']==rs and re.search(PATTERNS[trait],x['trait'] or '',re.I)
                 and 'inv-norm transformed' not in (x['trait'] or '').lower()]
        matches.append(dict(rsid=rs, trait=trait, variant_key=row['key'], matched_signals=len(found),
            OT_studies=';'.join(x['study'] for x in found),
            OT_PIPs=';'.join(str(x['OT_PIP']) if x['OT_PIP'] is not None else 'NA' for x in found),
            top3_signal_L2G_symbols=';'.join('/'.join(y['target']['approvedSymbol'] for y in x['L2G']) for x in found),
            cohorts=';'.join('/'.join(x['cohorts'] or []) for x in found),
            query_scope='whole GWAS variant membership; conservative source-trait name match; empty is not zero PIP'))
    with (folder/'six_candidate_OT_trait_matches.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=matches[0],delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(matches)
    print([(x['rsid'],x['trait'],x['matched_signals']) for x in matches])


if __name__=='__main__':
    main()
