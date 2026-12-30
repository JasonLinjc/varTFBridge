"""Combine position, measured expression and existing regulatory/trait evidence."""
from collections import defaultdict
from position import inputs, read, write, old, ld, pilot_key, union, Path, json

sites=inputs()
contexts={r['key']:r for r in read('positions.tsv')}
gene_dict={r['stable_id']:r for r in read('gene_dictionary.tsv')}
def stable(gid):return gid.split('.')[0]
def symbol(gid, fallback):return gene_dict.get(stable(gid),{}).get('gene') or fallback
ext=Path('../foodie984_opentargets_20261120/collection')
rna=Path('../foodie_three_cell_20261020/resources_v2')
assert json.loads((rna/'results/resource_validation.json').read_text())['passed_structural_checks']
pilot=read(old/'rs945631_pilot.tsv')
pc={r['rsid']:pilot_key(r) for r in pilot}
links=defaultdict(list)
for r in read(ld/'direct_gene_links.tsv'):
    links[r['key']].append(r)
for r in read('../rs945631_ast_ld_review_20261120/direct_links.tsv'):
    k=pc[r['rsid']];links[k].append(dict(key=k,cell='HepG2',gene=r['gene'],gene_id=r['id'],score=r['score'],
                                         accession='ENCFF775WBY',start0=r['start0'],end0=r['end0']))
fits=read(old/'fit_summary.tsv')
comps=read(old/'comparison.tsv')
targets=read(old/'candidate_summary.tsv')
by_id={r['i']:r['key'] for r in comps if r['rsid']==r['candidate']}
pairs={(r['key'],r['trait']) for r in comps}|{(k,'aspartate_aminotransferase') for k in pc.values()}
def otkey(k):
    s=sites[k]
    if s['seq_QC']!='True':return None
    return '_'.join([s['chrom'][3:],s['pos'],s['ref'],s['alt']])
ot_pairs={(otkey(k),t):k for k,t in pairs if otkey(k)}
ot_coverage={(r['id'],r['trait']):r for r in read(ext/'trait_variant_summary.tsv') if (r['id'],r['trait']) in ot_pairs}
ot=defaultdict(list)
for r in read(ext/'same_signal_same_gene.tsv.gz'):
    pair=(r['id'],r['trait'])
    if pair in ot_pairs:
        assert float(r['L2G'])>=.5 and float(r['QTL_H4'])>=.8
        ot[ot_pairs[pair],r['trait']].append(r)
txs=read('transcript_context.tsv.gz')
gene_tpm={}; tx_tpm={}
tids={r['transcript_id'] for r in txs}
rna_files={}
for p in (rna/'metadata').glob('ENCFF*.json'):
    m=json.loads(p.read_text())
    if m.get('output_type')=='transcript quantifications':
        cell=m['biosample_ontology']['term_name'];reps=m['biological_replicates']
        if len(reps)==1:rna_files[cell,reps[0]]=p.stem
for c in {s['cell'] for s in sites.values()}:
    for rep in [1,2]:
        gene_tpm[c,rep]={r['gene_id']:r['tpm'] for r in read(rna/f'prepared/{c}.rep{rep}.genes.tsv')}
        tx_tpm[c,rep]={r['transcript_id']:r['tpm'] for r in read(rna/f'prepared/{c}.rep{rep}.transcripts.tsv') if r['transcript_id'] in tids}
for r in txs:
    for rep in [1,2]:
        r[f'exact_version_RNA_TPM_rep{rep}']=tx_tpm[r['cell'],rep].get(r['transcript_id'],'')
write('transcripts_RNA.tsv.gz',txs)
def expr(c,g,rep):return gene_tpm[c,rep].get(stable(g),'')
ledger=[]
for k,ls in links.items():
    for r in ls:
        c=r['cell']; g=r['gene_id']
        ledger.append(dict(**r,gencode49_name=symbol(g,r['gene']),gene_TPM_rep1=expr(c,g,1),gene_TPM_rep2=expr(c,g,2),
                           RNA_file_rep1=rna_files.get((c,1),''),RNA_file_rep2=rna_files.get((c,2),''),
                           variant_scope=contexts[k]['genomic_scope']))
write('regulatory_gene_links.tsv',ledger)
write('same_trait_OT_evidence.tsv.gz',[dict(variant_key=k,**r) for (k,_),arr in sorted(ot.items()) for r in arr])
def evidence(k,trait):
    c=sites[k]['cell']; src=contexts[k]
    o=ot[k,trait]; coverage=ot_coverage.get((otkey(k),trait))
    og={stable(r['gene_id']):r['gene'] for r in o}
    lg={stable(r['gene_id']):r['gene'] for r in links[k]}
    linked=[]
    for g,name in sorted(lg.items(),key=lambda t:symbol(*t)):
        linked.append(f"{symbol(g,name)}({expr(c,g,1) or 'NA'}/{expr(c,g,2) or 'NA'})")
    if coverage:status=coverage['lookup_status']+';same_trait_CS='+coverage['same_trait_CS']
    else:status='outside_cached_variant_trait_scope' if otkey(k) else 'unresolved_indel'
    return {**{a:b for a,b in src.items() if a not in ['key','rsid','cell']},
            'rE2G_genes_v49':union(symbol(g,n) for g,n in lg.items()),
            'linked_gene_TPM_rep1_rep2':';'.join(linked),'OT_cache_status':status,
            'OT_same_trait_joint_genes_v49':union(symbol(g,n) for g,n in og.items()),
            'rE2G_and_OT_same_gene_v49':union(symbol(g,og[g]) for g in og.keys() & lg.keys())}

def join(name, rows, get):
    result=[]
    for r in rows:
        k,t=get(r)
        add=evidence(k,t)
        assert not (add.keys() & r.keys())
        result.append(dict(**r,**add))
    write(name+'.tsv',result)
    return result
candidate=join('candidate_summary',targets,lambda r:(by_id[r['example_fit_id']],r['example_trait']))
ff=join('fit_summary',fits,lambda r:(by_id[r['i']],r['trait']))
cc=join('comparison',comps,lambda r:(r['key'],r['trait']))
pp=join('rs945631_pilot',pilot,lambda r:(pilot_key(r),'aspartate_aminotransferase'))
for new in ff:
    assert new['rE2G_and_OT_same_gene_v49']==new['shared_gene'],new['rsid']
for new in cc:
    ls=links[new['key']]
    assert union(r['gene'] for r in ls)==new['direct_genes']
    cats=new['gene_context'].split(';')
    def names(vals):
        return union(v.rsplit(':',1)[0] for v in cats if ':' in v and v.rsplit(':',1)[1] in vals)
    assert names({'CDS','start_codon','stop_codon'})==new['CDS_genes']
    assert names({'UTR','5prime_UTR','3prime_UTR'})==new['UTR_genes']
print('Validated four tables:',len(candidate),len(ff),len(cc),len(pp),'and',len(ledger),'direct links',flush=True)
print('RNA sources',rna_files,flush=True)
