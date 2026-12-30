from fetch import *
from traits import match


def select():
    byid=defaultdict(set)
    for r in rows(HITS):
        byid[r['variant_key'].replace(':','_').replace('>','_')].add(r['trait'])
    selected=defaultdict(set)
    matches=[]
    for v,ts in sorted(byid.items()):
        obj=json.loads((D/'members'/(v+'.json')).read_text())
        if not obj:continue
        for r in obj['credibleSets']['rows']:
            for t in ts:
                status=match(r['study']['traitFromSource'],t)
                if status:
                    s=r['studyLocusId']
                    selected[s].add(v)
                    matches.append(dict(id=v,trait=t,trait_match=status,signal=s,study=r['study']['id'],
                                        ot_trait=r['study']['traitFromSource'],mapped=r['study']['traitFromSourceMappedIds']))
    save(D/'matched.json',matches)
    return {s:sorted(v) for s,v in selected.items()}


def fetch_signals():
    variants=select()
    print("Selected study loci",len(variants),flush=True)
    size=100
    def make(g):
        out=[]
        for i,(s,kind,p) in enumerate(g):
            opt='page:{index:'+str(p)+',size:'+str(size)+'}'
            l2g='l2GPredictions('+opt+'){count rows{score target{id approvedSymbol}}}'
            coloc='colocalisation(studyTypes:[eqtl,sqtl,sceqtl,scsqtl],'+opt+'){count rows{colocalisationMethod h4 clpp otherStudyLocus{studyLocusId qtlGeneId qualityControls study{studyType target{id approvedSymbol} biosample{biosampleName}}}}}'
            locus='locus(variantIds:'+json.dumps(variants[s])+',page:{index:0,size:'+str(max(1,len(variants[s])))+'}){count rows{variant{id} posteriorProbability}}'
            assert len(variants[s])<=100
            metadata='finemappingMethod qualityControls study{id cohorts publicationFirstAuthor pubmedId qualityControls}'
            query=(metadata+' '+locus+' '+l2g+' '+coloc) if kind=='both' else (l2g if kind=='l2g' else coloc)
            out.append('a'+str(i)+':credibleSet(studyLocusId:"'+s+'"){studyLocusId '+query+'}')
        return token('signals_v1',[(s,k,p,variants[s]) for s,k,p in g]),' '.join(out)
    first=requests([(s,'both',0) for s in sorted(variants)],make,8)
    more=[]
    fields={'l2g':'l2GPredictions','coloc':'colocalisation'}
    for (s,_,p),o in first.items():
        assert o['studyLocusId']==s
        for k,field in fields.items():
            more.extend((s,k,p) for p in range(1,(o[field]['count']+size-1)//size))
    extra=requests(more,make,8)
    for (s,_,p),o in first.items():
        for k,f in fields.items():
            n=o[f]['count']
            for i in range(1,(n+size-1)//size):
                moredata=extra[s,k,i][f]
                assert n==moredata['count']
                o[f]['rows']+=moredata['rows']
            assert len(o[f]['rows'])==n
        assert o['locus']['count']==len(o['locus']['rows'])==len(variants[s])
        assert {r['variant']['id'] for r in o['locus']['rows']}==set(variants[s])
        save(D/'signals'/(s+'.json'),o)
    end=ask('release_end','query { meta { name dataVersion {year month iteration} apiVersion{x y z} dataPrefix } }')
    assert end==json.loads((D/'release_start.json').read_text())['data']
    print('COMPLETE signals',len(first),len(extra),flush=True)

if __name__=='__main__':
    fetch_signals()
