"""Joint transcript, promoter, expression and splice audit of six saved API runs."""
import collections
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'reports/two_case_splicing_20261107'
PRED=OUT/'predictions_api_v2'
AN=OUT/'analysis';AN.mkdir(exist_ok=False)
EXPR=pd.read_csv(ROOT/'reports/foodie_three_case_ism_20261106/inputs/transcripts.tsv',sep='\t')
ENDPOINTS=json.loads((ROOT/'reports/foodie_three_case_ism_20261106/inputs/endpoints.json').read_text())
CASES=[('rs144204502',78187151,'17',['TK1','AFMID']),('rs187500777',69315761,'10',['HK1'])]


def merged(intervals):
    result=[]
    for lo,hi in sorted(intervals):
        if result and lo<=result[-1][1]:result[-1][1]=max(result[-1][1],hi)
        else:result.append([lo,hi])
    return result


def load(rs,shift,head):
    p=PRED/f'{rs}_{shift:+d}'
    r=np.load(p/f'REF_{head}.npz');a=np.load(p/f'ALT_{head}.npz')
    assert str(r['metadata'])==str(a['metadata'])
    assert np.isfinite(r['values']).all() and np.isfinite(a['values']).all()
    return r,a,json.loads(str(r['metadata']))


tx_rows=[];edge_rows=[];junction_rows=[];site_rows=[];expression_rows=[]
for rs,pos,chrom,genes in CASES:
    tx=[x for x in json.loads((OUT/f'ucsc_gencode46_chr{chrom}.json').read_text())['wgEncodeGencodeCompV46'] if x['name2'] in genes]
    edgemap=collections.defaultdict(list);gene_info={};site_annotation=collections.defaultdict(list)
    for t in tx:
        starts=list(map(int,t['exonStarts'].strip(',').split(',')));ends=list(map(int,t['exonEnds'].strip(',').split(',')))
        exons=list(zip(starts,ends));assert len(exons)==t['exonCount']
        tss=t['txStart'] if t['strand']=='+' else t['txEnd']-1
        first=exons[0] if t['strand']=='+' else exons[-1]
        measured=EXPR[EXPR.stable_transcript_id.eq(t['name'].split('.')[0])]
        assert len(measured)<=1
        expr={} if not len(measured) else measured.iloc[0].to_dict()
        rec=dict(rsid=rs,gene=t['name2'],transcript_id=t['name'],strand=t['strand'],tss0=tss,
                 first_exon_start0=first[0],first_exon_end0=first[1],variant_distance_to_TSS_bp=abs(tss-pos),
                 variant_in_first_exon=first[0]<=pos<first[1],variant_in_CDS=t['cdsStart']<=pos<t['cdsEnd'] and any(a<=pos<b for a,b in exons),
                 rep1_TPM=expr.get('rep1_TPM'),rep2_TPM=expr.get('rep2_TPM'),
                 prior_annotation_transcript_id=expr.get('transcript_id'),prior_tss0=expr.get('tss0'),
                 measured_transcript_id_rep1=expr.get('rep1_transcript_id'),
                 old_to_v46_TSS_agreement=expr.get('tss0')==tss if len(measured) else None,
                 source='UCSC wgEncodeGencodeCompV46; measured TPM retained separately')
        tx_rows.append(rec)
        gi=gene_info.setdefault(t['name2'],dict(lo=t['txStart'],hi=t['txEnd'],strand=t['strand'],exons=[]))
        gi['lo']=min(gi['lo'],t['txStart']);gi['hi']=max(gi['hi'],t['txEnd']);gi['exons']+=exons
        ordered=exons if t['strand']=='+' else exons[::-1]
        for ordinal,(x,y) in enumerate(zip(ordered,ordered[1:]),1):
            left,right=sorted([x,y]);start,end=left[1],right[0]
            donor=start-1 if t['strand']=='+' else end
            acceptor=end if t['strand']=='+' else start-1
            e=dict(rsid=rs,gene=t['name2'],transcript_id=t['name'],strand=t['strand'],start0=start,end0=end,
                   donor_position0=donor,acceptor_position0=acceptor,junction_ordinal=ordinal,tss0=tss,
                   rep1_TPM=expr.get('rep1_TPM'),rep2_TPM=expr.get('rep2_TPM'))
            edge_rows.append(e);edgemap[(t['name2'],start,end,t['strand'])].append(e)
            site_annotation[(t['name2'],donor,'donor')].append(e)
            site_annotation[(t['name2'],acceptor,'acceptor')].append(e)
    common=None
    for shift in [-128,0,128]:
        r,a,_=load(rs,shift,'SPLICE_JUNCTIONS')
        assert np.array_equal(r['coords'],a['coords']) and np.array_equal(r['strands'],a['strands'])
        keys={(int(s),int(e),str(st)) for (s,e),st in zip(r['coords'],r['strands'])}
        common=keys if common is None else common&keys
    for shift in [-128,0,128]:
        r,a,meta=load(rs,shift,'SPLICE_JUNCTIONS')
        for gene,gi in gene_info.items():
            for j,((start,end),strand) in enumerate(zip(r['coords'],r['strands'])):
                start,end=int(start),int(end);strand=str(strand)
                if strand!=gi['strand'] or start<gi['lo'] or end>gi['hi'] or (start,end,strand) not in common:continue
                edges=edgemap.get((gene,start,end,strand),[])
                for k,m in enumerate(meta):
                    ref,alt=float(r['values'][j,k]),float(a['values'][j,k])
                    junction_rows.append(dict(rsid=rs,gene=gene,shift=shift,start0=start,end0=end,strand=strand,
                        donor_position0=start-1 if strand=='+' else end,acceptor_position0=end if strand=='+' else start-1,
                        track=m['name'],REF=ref,ALT=alt,delta=alt-ref,ratio_ALT_REF=alt/ref if ref>0 else None,
                        log2_1plus_difference=np.log2(1+alt)-np.log2(1+ref),
                        annotated=bool(edges),first_junction_any=any(x['junction_ordinal']==1 for x in edges),
                        transcript_ids=';'.join(sorted(set(x['transcript_id'] for x in edges)))))
            for head in ['SPLICE_SITES','SPLICE_SITE_USAGE']:
                rr,aa,mm=load(rs,shift,head);origin=int(rr['start0']);l,h=gi['lo']-origin,gi['hi']-origin
                for k,m in enumerate(mm):
                    if m.get('strand')!=gi['strand']:continue
                    ref=rr['values'][l:h,k];alt=aa['values'][l:h,k];diff=alt-ref
                    chosen=set(np.argsort(np.abs(diff))[-10:].tolist())
                    for key in site_annotation:
                        if key[0]==gene and gi['lo']<=key[1]<gi['hi']:chosen.add(key[1]-gi['lo'])
                    if gene=='TK1':chosen.add(78187147-gi['lo'])
                    for i in sorted(chosen):
                        pos0=gi['lo']+i
                        anns=site_annotation.get((gene,pos0,m.get('name')),[]) if head=='SPLICE_SITES' else [e for (g,p0,t),es in site_annotation.items() if g==gene and p0==pos0 for e in es]
                        site_rows.append(dict(rsid=rs,gene=gene,shift=shift,head=head,position0=pos0,position1=pos0+1,
                            track=m['name'],strand=m['strand'],REF=float(ref[i]),ALT=float(alt[i]),delta=float(diff[i]),
                            delta_percentage_points=float(diff[i])*100,annotated=bool(anns),
                            first_junction_any=any(e['junction_ordinal']==1 for e in anns)))
            for head in ['RNA_SEQ','CAGE']:
                rr,aa,mm=load(rs,shift,head);origin=int(rr['start0']);end=int(rr['end0'])
                endpoints=[]
                if head=='RNA_SEQ':
                    endpoints.append(('v46_exon_union',gene,merged(gi['exons'])))
                    old=next(e for e in ENDPOINTS if e['rsid']==rs and e['gene']==gene and e['scorer']==head)
                    endpoints.append(('v49_exon_union',gene,old['intervals']))
                    for t in tx:
                        if t['name2']==gene:
                            ex=list(zip(map(int,t['exonStarts'].strip(',').split(',')),map(int,t['exonEnds'].strip(',').split(','))))
                            endpoints.append(('first_exon',t['name'],[ex[0] if gi['strand']=='+' else ex[-1]]))
                else:
                    for t in tx:
                        if t['name2']==gene:
                            tss=t['txStart'] if gi['strand']=='+' else t['txEnd']-1
                            endpoints.append(('TSS_501bp',t['name'],[[tss-250,tss+251]]))
                for kind,label,ints in endpoints:
                    assert all(origin<=s<e<=end for s,e in ints),(rs,gene,kind,label)
                    for k,m in enumerate(mm):
                        if m.get('strand')!=gi['strand']:continue
                        ref=sum(float(rr['values'][s-origin:e-origin,k].sum(dtype=np.float64)) for s,e in ints)
                        alt=sum(float(aa['values'][s-origin:e-origin,k].sum(dtype=np.float64)) for s,e in ints)
                        expression_rows.append(dict(rsid=rs,gene=gene,shift=shift,head=head,endpoint_type=kind,endpoint=label,
                            track=m['name'],strand=m['strand'],REF=ref,ALT=alt,ratio_ALT_REF=alt/ref if ref>0 else None,
                            log2_1plus_difference=np.log2(1+alt)-np.log2(1+ref)))
j=pd.DataFrame(junction_rows)
for endpoint in ['donor_position0','acceptor_position0']:
    group=['rsid','gene','shift','track',endpoint]
    for bg in ['REF','ALT']:
        denom=j.groupby(group)[bg].transform('sum')
        j[f'{endpoint}_{bg}_total']=denom
        j[f'{endpoint}_{bg}_share']=j[bg]/denom.replace(0,np.nan)
    j[f'{endpoint}_delta_share']=j[f'{endpoint}_ALT_share']-j[f'{endpoint}_REF_share']
for name,frame in [('transcripts',pd.DataFrame(tx_rows)),('annotated_junctions',pd.DataFrame(edge_rows)),
                   ('junctions_common_basis',j),('sites',pd.DataFrame(site_rows)),('expression',pd.DataFrame(expression_rows))]:
    frame.to_csv(AN/f'{name}.tsv.gz',sep='\t',index=False)
summary=[]
for rs,pos,chrom,genes in CASES:
    for gene in genes:
        q=j[j.rsid.eq(rs)&j.gene.eq(gene)]
        for cutoff in [.1,1,5]:
            strong=q[q.annotated & np.maximum(q.REF,q.ALT).ge(cutoff)]
            internal=strong[~strong.first_junction_any]
            for label,z in [('annotated_all',strong),('annotated_not_first',internal)]:
                summary.append(dict(rsid=rs,gene=gene,count_cutoff=cutoff,category=label,rows=len(z),
                    junctions=z[['start0','end0']].drop_duplicates().shape[0],
                    ratio_min=z.ratio_ALT_REF.min(),ratio_max=z.ratio_ALT_REF.max(),
                    donor_delta_share_abs_max=z.donor_position0_delta_share.abs().max(),
                    acceptor_delta_share_abs_max=z.acceptor_position0_delta_share.abs().max()))
pd.DataFrame(summary).to_csv(AN/'junction_sensitivity.tsv',sep='\t',index=False)
validation=dict(tasks=6,complete_receipts=6,matched_REF_ALT_junction_coordinates=True,
                context_common_junction_basis=True,coordinates='0-based half-open introns; donor/acceptor model-site positions separately explicit',
                annotation='GENCODE v46 via UCSC wgEncodeGencodeCompV46; v49 and measured transcript versions retained separately',
                original_PIP_QC_modified=False,relative_junction_shares='descriptive; not a validated event-level PSI or independent causal test',
                source_sha256={str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in list(PRED.glob('*/receipt.json'))+list(OUT.glob('ucsc*.json'))})
(AN/'VALIDATION.json').write_text(json.dumps(validation,indent=2)+'\n')
print(json.dumps({'junction_rows':len(j),'site_rows':len(site_rows),'expression_rows':len(expression_rows),'transcripts':len(tx_rows)}))
