from common import *
k='rs544453779' if i=='6' else 'rs8103761'
data=json.load(open('small/'+i+'.results.json'))
oldrun=json.load(open('../k562_5_finemapping_followup_20261224/small/'+i+'.fits.json'))
out=[]
for r in data['runs']:
    folder=Path('work')/(r['method']+'.'+r['job'])
    groups={}
    if r['method']=='fm':
        historical={x['rsid'] for x in oldrun['members'] if x['base_same_target_CS']}
        with open(folder/('output.cred'+str(r['mode']))) as f:
            for row in csv.DictReader((s for s in f if not s.startswith('#')),delimiter=' ',skipinitialspace=True):
                for j in range(1,r['mode']+1):
                    key='cred'+str(j)
                    if row[key]!='NA':groups.setdefault(key,{})[row[key]]=float(row['prob'+str(j)])
    else:
        historical={x['rsid'] for x in oldrun['members'] if x['SuSiE_same_target_CS']}
        for row in rows(folder/'credible_sets.tsv'):groups.setdefault(row['credible_set'],{})[row['rsid']]=float(row['pip'])
    assert set(r['CS'])==set().union(*(set(G) for G in groups.values() if t in G))
    for key in [t,k]:
        hits={j:G for j,G in groups.items() if key in G}
        out.append(dict(run=r['run'],variant=key,pip=r['pip' if key==t else 'proxy_pip'],member=bool(hits),labels=list(hits),
            sizes=[len(G) for G in hits.values()],lead=[max(G,key=G.get) for G in hits.values()],
            other_present=[(t if key==k else k) in G for G in hits.values()],
            overlap_historical_target=[len(historical&set(G)) for G in hits.values()],
            members=[','.join(G) for G in hits.values()]))
save('competition',out)
print(i,len(out))
