from collections import Counter
from fetch import *


def tsv(p,records,fields=None):
    fields=fields or list(dict.fromkeys(k for r in records for k in r))
    with (gzip.open(p,'xt') if p.suffix=='.gz' else p.open('x')) as f:
        w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(records)


def join(items):
    return ';'.join(sorted({str(x) for x in items if x is not None and x!=''}))


def ctx(cell,bio):
    b=(bio or '').lower()
    if cell=='HepG2':return ('liver' in b or 'hepatocyte' in b) and 'macrophage' not in b
    if cell=='K562':return any(x in b for x in ('erythroblast','erythroid','reticulocyte','k562'))
    if cell=='GM12878':return 'lymphoblastoid' in b or 'b cell' in b or 'b lymphocyte' in b
    return False


def collect(output):
    assert (D/'cache/release_end.json').exists()
    output.mkdir()
    hits=rows(HITS)
    byv=defaultdict(list);byt=defaultdict(list)
    for r in hits:
        v=r['variant_key'].replace(':','_').replace('>','_')
        byv[v].append(r);byt[v,r['trait']].append(r)
    priority=defaultdict(set)
    for r in rows(COL/'priority_variant_summary.tsv'):
        priority[r['variant_key'].replace(':','_').replace('>','_'),r['trait']].add(r['cell'])
    edges=defaultdict(set)
    for e in rows(COL/'three_cell_network_edges.tsv.gz'):
        if e['expressed_TF_and_target']=='True':
            edges[e['variant_key'].replace(':','_').replace('>','_'),e['target_gene_id'].split('.')[0]].add((e['cell_context'],e['human_tf_symbols']))
    matched=defaultdict(list)
    for r in json.loads((D/'matched.json').read_text()):
        matched[r['signal']].append(r)
    all_members=[]; status={}; annotation={}
    for v,rs in byv.items():
        a=json.loads((D/'members'/(v+'.json')).read_text())
        status[v]='exact_key_not_found' if a is None else ('found_with_GWAS_CS' if a['credibleSets']['count'] else 'found_no_GWAS_CS')
        annotation[v]=dict(OT_rsIds=join(a['rsIds'] or []) if a else '',OT_most_severe=(a['mostSevereConsequence'] or {}).get('label','') if a else '',
                           all_GWAS_CS=a['credibleSets']['count'] if a else None)
        if a:
            all_members.extend(dict(id=v,signal=r['studyLocusId'],study=r['study']['id'],trait=r['study']['traitFromSource'],mapped=join(r['study']['traitFromSourceMappedIds'] or [])) for r in a['credibleSets']['rows'])
    tsv(output/'all_GWAS_memberships.tsv.gz',all_members)
    sigrows=[];genelist=[]; overview={};same=defaultdict(list);joint=defaultdict(list)
    for sid,members in matched.items():
        s=json.loads((D/'signals'/(sid+'.json')).read_text())
        probabilities={r['variant']['id']:r['posteriorProbability'] for r in s['locus']['rows']}
        l2={r['target']['id']:r for r in s['l2GPredictions']['rows']}
        others=s['colocalisation']['rows']
        for m in members:
            v,t=m['id'],m['trait']
            assert m['study']==s['study']['id'] and v in probabilities
            pip=probabilities[v]
            assert pip is None or 0<=pip<=1
            cohorts=s['study']['cohorts'] or []
            sr=dict(id=v,trait=t,signal=sid,OT_study=m['study'],OT_trait=m['ot_trait'],label_match=m['trait_match'],
                    OT_PIP=pip,method=s['finemappingMethod'],GWAS_QC=join(s['study']['qualityControls'] or []),
                    locus_QC=join(s['qualityControls'] or []),cohorts=join(cohorts),pubmed=s['study']['pubmedId'],
                    n_l2g=len(l2),n_QTL_colocs=len(others))
            sigrows.append(sr);same[v,t].append(sr)
            for q in others:
                z=q['otherStudyLocus']; study=z['study']
                g=study.get('target') or {}
                gid=g.get('id') or z.get('qtlGeneId')
                if gid not in l2:continue
                lg=l2[gid];h4=q['h4'];score=lg['score']
                if h4 is None or score is None or h4<.8 or score<.5:continue
                bio=(study.get('biosample') or {}).get('biosampleName','')
                contexts=edges[v,gid]
                chosen=priority[v,t]
                relevant=[(c,tf) for c,tf in contexts if c in chosen]
                tissue=[(c,tf) for c,tf in relevant if ctx(c,bio)]
                gx=dict(id=v,rsid=byv[v][0]['rsid'],trait=t,signal=sid,study=m['study'],OT_PIP=pip,method=s['finemappingMethod'],
                        gene_id=gid,gene=lg['target']['approvedSymbol'],L2G=score,QTL_H4=h4,
                        coloc_method=q['colocalisationMethod'],CLPP=q['clpp'],QTL_type=study['studyType'],
                        biosample=bio,QTL_signal=z['studyLocusId'],QTL_QC=join(z['qualityControls'] or []),
                        locus_QC=sr['locus_QC'],GWAS_QC=sr['GWAS_QC'],cohorts=sr['cohorts'],
                        priority_network_cell=join(c for c,tf in relevant),matched_lineage=join(c for c,tf in tissue),
                        matched_motif_TFs=join(tf for c,tf in tissue))
                genelist.append(gx);joint[v,t].append(gx)
    tsv(output/'matched_GWAS_memberships.tsv.gz',sigrows)
    tsv(output/'same_signal_same_gene.tsv.gz',genelist)
    ts=[];examples=[]; pervariant=defaultdict(list)
    for (v,t),hr in sorted(byt.items()):
        s=same[v,t];g=joint[v,t]
        strong=[x for x in s if x['OT_PIP'] is not None and x['OT_PIP']>=.5 and 'susie' in str(x['method']).lower()]
        best=max((float(x['finemap_pip']) for x in hr))
        both=[x for x in g if x['matched_lineage'] and x['signal'] in {j['signal'] for j in strong} and best>=.5]
        row=dict(id=v,rsid=hr[0]['rsid'],trait=t,panel_locus_PIP=' | '.join(f"{q['panels']}/{q['locus_id']}/{q['finemap_pip']}" for q in hr),
                 cells=hr[0]['footprint_cells'],priority_cells=join(priority[v,t]),lookup_status=status[v],**annotation[v],
                 same_trait_CS=len(s),OT_max_PIP=max((x['OT_PIP'] for x in s if x['OT_PIP'] is not None),default=None),
                 OT_SuSiE_PIP_ge_0_5=len(strong),joint_genes=join(x['gene'] for x in g),
                 same_gene_in_priority_network=join(x['gene'] for x in g if x['priority_network_cell']),
                 same_gene_in_matching_lineage=join(x['gene'] for x in g if x['matched_lineage']),
                 high_PIP_both_and_lineage_genes=join(x['gene'] for x in both))
        pervariant[v].append(row);ts.append(row)
        for gene in sorted(set(x['gene'] for x in both)):
            candidates=[x for x in both if x['gene']==gene]
            top=max(candidates,key=lambda x:(x['OT_PIP'],x['QTL_H4'],x['L2G']))
            examples.append(dict(project_max_FINEMAP=best,OT_consequence=annotation[v]['OT_most_severe'],**top))
    tsv(output/'trait_variant_summary.tsv',ts)
    vr=[]
    for v,rs in sorted(byv.items()):
        mm=pervariant[v]
        vr.append(dict(id=v,rsid=join(r['rsid'] for r in rs),trait=join(r['trait'] for r in rs),footprint_cells=rs[0]['footprint_cells'],
                       lookup_status=status[v],**annotation[v],same_trait_CS=sum(x['same_trait_CS'] for x in mm),
                       matched_traits=join(x['trait'] for x in mm if x['same_trait_CS']),joint_genes=join({g for x in mm for g in x['joint_genes'].split(';')}),
                       network_lineage_genes=join({g for x in mm for g in x['same_gene_in_matching_lineage'].split(';')}),
                       high_PIP_network_lineage_genes=join({g for x in mm for g in x['high_PIP_both_and_lineage_genes'].split(';')})))
    tsv(output/'all984.tsv',vr)
    tsv(output/'high_PIP_network_examples.tsv',examples,list(examples[0]) if examples else ['id','trait','gene'])
    assert len(vr)==984 and len(ts)==len(byt) and len(sigrows)==sum(x['same_trait_CS'] for x in ts)
    assert all(len({x['footprint_cells'] for x in rs})==1 for rs in byv.values())
    summary=dict(source_sha256=hashlib.sha256(HITS.read_bytes()).hexdigest(),OT_release=json.loads((D/'release_start.json').read_text())['data']['meta'],
                 fits_variant_rows=len(hits),variants=len(vr),variant_traits=len(ts),states=Counter(status.values()),
                 any_GWAS_CS_memberships=len(all_members),same_trait_variants=sum(x['same_trait_CS']>0 for x in vr),
                 same_trait_records=len(sigrows),same_trait_distinct_signals=len(matched),same_trait_variant_traits=sum(bool(x['same_trait_CS']) for x in ts),
                 same_signal_L2G_and_H4_variants=sum(bool(x['joint_genes']) for x in vr),
                 priority_network_same_gene_variants=len({x['id'] for x in ts if x['same_gene_in_priority_network']}),
                 priority_network_matched_lineage_variants=sum(bool(x['network_lineage_genes']) for x in vr),
                 high_PIP_and_lineage_variants=sum(bool(x['high_PIP_network_lineage_genes']) for x in vr),
                 method_counts=Counter(x['method'] for x in sigrows))
    (output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':collect(Path(sys.argv[1]))
