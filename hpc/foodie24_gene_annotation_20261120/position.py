"""Annotate panel anchor bases against all GENCODE v49 transcripts, strand-aware."""
import csv
import gzip
import hashlib
import json
import re
from bisect import bisect_left, bisect_right
from collections import defaultdict
from pathlib import Path

old = Path('../foodie24_chromatin_20261120')
ld = Path('../foodie24_ld_competitors_20261120')
gtf = Path('/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.annotation.gtf')


def read(path):
    fn = gzip.open if str(path).endswith('.gz') else open
    with fn(path,'rt') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def write(path, rows):
    fn = gzip.open if str(path).endswith('.gz') else open
    with fn(path,'xt') as f:
        w = csv.DictWriter(f,rows[0],delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def union(values):
    return ';'.join(sorted(set(values)-{''}))


def pilot_key(r):
    return f"{r['chrom']}:{r['pos']}:{r['ref']}>{r['alt']}"


def inputs():
    d={r['key']:r for r in read(ld/'variant_cells.tsv')}
    for r in read(old/'rs945631_pilot.tsv'):
        d[pilot_key(r)]=dict(key=pilot_key(r),rsid=r['rsid'],chrom=r['chrom'],pos=r['pos'],ref=r['ref'],alt=r['alt'],cell='HepG2',seq_QC='True')
    assert len(d)==402
    return d


def run():
    sites=inputs()
    spans={r['key']:int(r['end0']) for r in read(ld/'indel_span.tsv')}
    positions=defaultdict(set)
    for k,s in sites.items():
        p=int(s['pos'])
        positions[s['chrom']].update(range(p,spans.get(k,p)+1))
    positions={c:sorted(vals) for c,vals in positions.items()}
    tx={}; genes={}; starts=defaultdict(list); contained=defaultdict(set); body=defaultdict(set)
    features=defaultdict(lambda:defaultdict(set)); cds_bounds={}
    sha=hashlib.sha256()
    attr_re=re.compile(r'(\w+) "([^"]*)"')
    with gtf.open('rb') as f:
        for raw in f:
            sha.update(raw)
            if raw.startswith(b'#'):continue
            c,_,feat,lo,hi,_,strand,_,att=raw.decode().rstrip().split('\t',8)
            if c not in positions:continue
            if feat not in ('gene','transcript') and not relevant:continue
            a,b=int(lo),int(hi)
            coords=positions[c]
            ix=bisect_left(coords,a); end=bisect_right(coords,b)
            if feat=='gene':
                attr=dict(attr_re.findall(att))
                gid=attr['gene_id']; relevant=end>ix
                genes[gid]=(attr['gene_name'],attr['gene_type'])
                for pos in coords[ix:end]:body[c,pos].add(gid)
            elif feat=='transcript':
                attr=dict(attr_re.findall(att))
                assert attr['gene_id']==gid
                tid=attr['transcript_id']; tss=a if strand=='+' else b
                tx[tid]=(gid,attr['transcript_type'],strand,tss,'tag "MANE_Select"' in att)
                starts[c].append((tss,tid))
                for pos in coords[ix:end]:contained[c,pos].add(tid)
            elif feat in ('CDS','start_codon','stop_codon','exon','UTR'):
                assert f'transcript_id "{tid}"' in att
                if feat in ('CDS','start_codon','stop_codon'):
                    lower,upper=cds_bounds.get(tid,(a,b))
                    cds_bounds[tid]=(min(a,lower),max(b,upper))
                for pos in coords[ix:end]:features[c,pos][tid].add(feat)
    def location(c,p,t):
        fs=features[c,p].get(t,set())
        labels=set(fs)&{'CDS','start_codon','stop_codon'}
        if 'UTR' in fs:
            term='UTR'
            if t in cds_bounds:
                l,h=cds_bounds[t]
                if p<l or p>h:
                    term='5prime_UTR' if (p<l)==(tx[t][2]=='+') else '3prime_UTR'
            labels.add(term)
        if not labels:labels.add('exon_other' if 'exon' in fs else 'intron')
        return labels

    pos_results=[];details=[]; gdict={}
    for c,v in starts.items():
        v.sort()
    tcoords={c:[a for a,_ in v] for c,v in starts.items()}
    for k,s in sites.items():
        c=s['chrom']; p=int(s['pos']); end=spans.get(k,p); g=body[c,p]; tids=contained[c,p]
        coord=tcoords[c]; j=bisect_left(coord,p); dist=min(abs(p-z) for z in coord[max(0,j-1):j+1])
        around=starts[c][bisect_left(coord,p-max(2000,dist)):bisect_right(coord,p+max(2000,dist))]
        nearby={t for a,t in around if abs(a-p)<=2000}
        closest={t for a,t in around if abs(a-p)==dist}
        classes=defaultdict(set); spanclass=set()
        for pos in range(p,end+1):
            for t in contained[c,pos]:
                spanclass.update(genes[tx[t][0]][0]+':'+z for z in location(c,pos,t))
            if not body[c,pos]:spanclass.add('intergenic')
        for t in sorted(tids|nearby|closest):
            gid,typ,strand,tss,mane=tx[t]; name,gtype=genes[gid]
            signed=(p-tss)*(1 if strand=='+' else -1)
            loc=location(c,p,t) if t in tids else set()
            classes[gid].update(loc)
            details.append(dict(key=k,rsid=s['rsid'],cell=s['cell'],gene_id=gid,gene=name,gene_type=gtype,
                transcript_id=t,transcript_type=typ,MANE_Select=mane,strand=strand,TSS_hg38_1based=tss,
                signed_bp_from_TSS=signed,overlapping_transcript=t in tids,position_class=union(loc),
                nearest_TSS=t in closest,within_2kb_TSS=t in nearby))
        for gid in g:
            if not classes[gid]:classes[gid].add('genic_between_transcripts')
        anchor_class={genes[gid][0]+':'+v for gid in g for v in classes[gid]} or {'intergenic'}
        pos_results.append(dict(key=k,rsid=s['rsid'],cell=s['cell'],genomic_scope='SNV' if k not in spans else 'panel_anchor_unresolved_indel',
            body_genes=union(genes[gid][0] for gid in g),body_gene_ids=union(g),
            gene_context=union(anchor_class),nearest_TSS_genes=union(genes[tx[t][0]][0] for t in closest),
            nearest_TSS_abs_bp=dist,within_2kb_TSS_genes=union(genes[tx[t][0]][0] for t in nearby),
            indel_max_span_context=union(spanclass) if k in spans else ''))
    write('positions.tsv',pos_results);write('transcript_context.tsv.gz',details)
    Path('reference.json').write_text(json.dumps(dict(path=str(gtf),sha256=sha.hexdigest(),build='GRCh38',gencode=49,ensembl=115,variants=len(pos_results),transcript_rows=len(details)),indent=2))
    involved={r['gene_id'] for r in details}|{g for gs in body.values() for g in gs}
    write('gene_dictionary.tsv',[dict(gene_id=gid,stable_id=gid.split('.')[0],gene=name,gene_type=biotype)
          for gid,(name,biotype) in genes.items()])
    print(len(pos_results),len(details),flush=True)

if __name__=='__main__':run()
