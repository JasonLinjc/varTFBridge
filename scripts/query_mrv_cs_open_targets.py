"""Fetch four variants and their trait-matched signals with the OT skill client."""
import csv
import json
import re
import sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

import pip._vendor.requests as requests
sys.modules.setdefault('requests', requests)
HELPER=Path('/__vartfbridge__/query_helpers/opentargets-skill/scripts')
sys.path.insert(0,str(HELPER))
from opentargets_graphql import execute,parse_input

OUT=Path(__file__).resolve().parents[1]/'reports/cs_member_review_20261104/ot'
PROJECT=Path(__file__).resolve().parents[1]
IDS={'rs10133795':'14_23280407_A_T','rs2295124':'14_23286389_A_G','rs8022680':'14_23278730_G_C','rs8004215':'14_23278729_A_G'}
q1,q2=[x for x in (PROJECT/'reports/opentargets_candidate_review_20261010/queries.graphql').read_text().splitlines() if x.startswith('query')]


def call(label,query,variables):
    raw=OUT/(label+'.json')
    receipt=execute(parse_input(dict(query=query,variables=variables,max_items=4,max_depth=6,
                       timeout_sec=45,save_raw=True,raw_output_path=str(raw))))
    (OUT/(label+'.receipt.json')).write_text(json.dumps(receipt,indent=2)+'\n')
    if not receipt['ok']:
        raise RuntimeError(str(receipt))
    return json.loads(raw.read_text())['data']


def variant(rs):
    result=[]
    page=0
    while True:
        obj=call(rs+'_page'+str(page),q1,dict(id=IDS[rs],page=page))['variant']
        if obj is None:
            return rs,[]
        assert obj['id']==IDS[rs] and rs in obj['rsIds']
        group=obj['credibleSets'];result.extend(group['rows'])
        if len(result)>=group['count']:break
        if not group['rows']:raise ValueError('Pagination failed')
        page+=1
    return rs,result


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    signals={}
    records=[]
    for rs,obs in ThreadPoolExecutor(max_workers=4).map(variant,IDS):
        for x in obs:
            trait=x['study']['traitFromSource'] or ''
            match=re.search(r'(mean|average).*retic.*vol|retic.*(mean|average).*vol|retic.*vol.*(mean|average)|^MRV$',trait,re.I)
            pp=[m['posteriorProbability'] for m in x['locus']['rows']]
            records.append(dict(rsid=rs,study_locus=x['studyLocusId'],trait=trait,study=x['study']['id'],cohorts=x['study']['cohorts'],
                           method=x['finemappingMethod'],qc=x['qualityControls'],study_qc=x['study']['qualityControls'],OT_PIP=pp[0] if len(pp)==1 else None,
                           n=x['study']['nSamples'],MRV_name_match=bool(match),other_retic=bool(re.search('reticuloc',trait,re.I)),
                           L2G=x['l2GPredictions']['rows']))
            if match:signals[x['studyLocusId']]=x
    (OUT/'gwas_memberships.json').write_text(json.dumps(records,indent=2)+'\n')
    for sid in signals:
        call('signal_'+sid,q2,dict(id=sid))
        query="""query($sid:String!, $ids:[String!]!) {
          credibleSet(studyLocusId:$sid) {
            studyLocusId
            locus(variantIds:$ids,page:{index:0,size:10}) {
              count rows { variant { id rsIds } posteriorProbability }
            }
          }
        }"""
        call('signal_members_'+sid,query,dict(sid=sid,ids=list(IDS.values())))
    print(json.dumps({r:len([x for x in records if x['rsid']==r]) for r in IDS}),len(signals))
    print(sorted(set(x['trait'] for x in records if x['other_retic'])))
    print([(x['rsid'],x['trait'],x['OT_PIP']) for x in records if x['MRV_name_match']])


if __name__=='__main__':
    main()
