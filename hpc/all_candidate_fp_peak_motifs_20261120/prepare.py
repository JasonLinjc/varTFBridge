"""Freeze the union of archived candidate panels; extract bounded local track intersections."""
import csv
import gzip
import hashlib
import json
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

repo=Path(__file__).resolve().parents[2]
report=repo/'reports'
out=Path(sys.argv[1])
def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter='\t')
def table(name,fields,values):
    with (out/name).open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(fields.split());w.writerows(values)
def filehash(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''):h.update(chunk)
    return h.hexdigest()

fa=repo/'data/reference/hg38.fa'
idx={a[0]:tuple(map(int,a[1:5])) for a in (s.split() for s in Path(str(fa)+'.fai').read_text().splitlines())}
fasta=fa.open('rb')
def ref(c,p,n):
    size,offset,w,l=idx[c]; i=p-1
    fasta.seek(offset+i//w*l+i%w);return fasta.read(n+n//w+3).replace(b'\n',b'')[:n].decode().upper()

sources=defaultdict(set); aliases=defaultdict(set); holds=[]; provenance={}
def add(c,p,r,a,rs,source):
    c=c.removeprefix('chr');p=int(p)
    key=f'{c}_{p}_{r}_{a}'
    if not re.fullmatch('[ACGT]+',r) or not re.fullmatch('[ACGT]+',a) or ref('chr'+c,p,len(r))!=r or r==a:
        holds.append([source,rs,c,p,r,a,'unresolved_or_reference_mismatch']);return
    sources[key].add(source);aliases[key].add(rs)
core_sources=['foodie984_opentargets_20261120/all984.tsv','cs_210_uniform_scope_20261105/all_210_evidence.tsv',
               'foodie_chain_rescreen_20261021/comprehensive_review_panel.tsv','k562_noncoding_scope_audit_20261102/bounded_experimental_review.tsv',
               'erythroid13_nonclump_k562fp_20261120/eligible.tsv','mch_nonclump_dual_pip_screen_20261120/qualified.tsv',
               'foodie82_hepg2_lipid_screen_20261113/footprint_hits.tsv','foodie82_hepg2_lipid_refresh_20261113/added_footprint_hits.tsv',
               'foodie24_ld_competitors_20261120/annotation.tsv','rs945631_ast_ld_review_20261120/comparison.tsv']
extra = len(sys.argv)>2
historical = ['latest_hg38_gwfm_foodie_tf_gene_20260920/latest_gwfm_pip01_foodie_tf_gene_priority.tsv',
              'candidate_finemap_panel_20261102/candidate_variant_inventory.tsv',
              'finemap_candidate_priority_20261010/prior13_reassessment.tsv',str(out.parent/'priority481_keys.tsv')]
held_only=extra and sys.argv[2]=='--held'
for source in ([] if held_only else historical if extra else core_sources):
    path=report/source;provenance[source]=filehash(path)
    for row in rows(path):
        rs=row.get('rsid') or row.get('gwfm_ids') or row.get('rsids') or row.get('queried_rsid') or ''
        if extra and (not row.get('variant_key') or '>' not in row['variant_key']):
            holds.append([source,rs,row.get('chrom',''),row.get('pos',''),row.get('ref',''),row.get('alt',''),'unresolved_source_key'])
            continue
        if 'id' in row and source.startswith('foodie984'):
            c,p,r,a=row['id'].split('_')
        elif 'A2' in row and 'chr' in row:
            c,p=row['chr'],int(row['pos']);a1,a2=row['A1'],row['A2'];candidates=[x for x in (a1,a2) if ref('chr'+c,p,len(x))==x]
            if len(candidates)!=1:
                holds.append([source,row['rsid'],c,p,a1,a2,'ambiguous_reference']);continue
            r=candidates[0];a=a2 if r==a1 else a1
        elif 'ref' in row and 'pos' in row:
            c,p,r,a=[row[k] for k in ('chrom','pos','ref','alt')]
        else:
            c,p,als=row['variant_key'].split(':');r,a=als.split('>')
        add(c,p,r,a,rs,source)
atlas=report/'foodie984_opentargets_20261120/all984.tsv'
expected={r['id']:set(r['footprint_cells'].split(';')) for r in rows(atlas)}
def split(k):
    c,p,r,a=k.split('_');return 'chr'+c,int(p),r,a
if held_only:
    # Restore two historical rsIDs using the archived lifted BED coordinate and native hg38 FASTA.
    old=repo/'data/GWFM_erythroids/credible_set_snpRes'
    for rs,name in [('rs34819705','Lymphocyte'),('rs118072619','LP')]:
        f=old/(name+'_credible_set_hg38.csv')
        with f.open() as src:
            x=next(r for r in csv.DictReader(src) if r['Name']==rs)
        c=x['Chromosome_hg38'];p=int(float(x['Start_hg38']))+1
        r=ref(c,p,1); al={x['A1'],x['A2']};assert r in al and len(al)==2
        add(c,p,r,(al-{r}).pop(),rs,str(f.relative_to(repo)))
    # Reference-only audit at reported anchors. Keep source ambiguity and do not assign guessed ALT.
    for path in [out.parent/'extra/held_keys.tsv',out.parent/'input/held_keys.tsv']:
        for row in rows(path):
            c=row['chrom'].removeprefix('chr')
            if 'chr'+c not in idx or not row['pos'].isdigit():
                holds.append(list(row.values()));continue
            pos=int(row['pos'])
            key=f'{c}_{pos}_{ref("chr"+c,pos,1)}_NA'
            sources[key].add(row['source']);aliases[key].add(row['rsid'])
elif extra:
    basekeys={r['id'] for r in rows(Path(sys.argv[2])/'candidate_sources.tsv')}
    table('historical_membership.tsv','id rsid sources',([k,';'.join(sorted(aliases[k])),';'.join(sorted(v))] for k,v in sorted(sources.items())))
    sources={k:v for k,v in sources.items() if k not in basekeys}
with (out/'variants.bed').open('w') as f:
    for k in sorted(sources):
        c,p,r,a=split(k);print(c,p-1,p-1+len(r),k,sep='\t',file=f)
table('candidate_sources.tsv','id rsid sources',([k,';'.join(sorted(aliases[k])),';'.join(sorted(v))] for k,v in sorted(sources.items())))
table('held_keys.tsv','source rsid chrom pos allele1 allele2 reason',holds)
def intersect(path,bed):
    proc=subprocess.Popen(['bedtools','intersect','-a',str(path),'-b',str(bed),'-wa','-wb'],stdout=subprocess.PIPE,text=True)
    for line in proc.stdout:yield line.rstrip().split('\t')
    if proc.wait():raise RuntimeError(path)
fps=set();seen=defaultdict(set);cells=[]
for path in sorted((repo/'data/FOODIE_latest_260818/PanCell21_NDR_FP/footprints').glob('*_NDR_Called_Footprints.bed')):
    cell=path.name.split('_NDR')[0];cells.append(cell);provenance[path.name]=filehash(path)
    for a in intersect(path,out/'variants.bed'):
        k=a[-1];fps.add((k,cell,a[0],int(a[1]),int(a[2])));seen[k].add(cell)
assert len(cells)==21 and (extra or all(seen[k]==v for k,v in expected.items()))
table('footprints.tsv','id cell chrom start end',sorted(fps))
peaks=set();assays=[]
for folder in sorted((repo/'data/TF_ChIP').glob('ENCODE_*_current_20260907_GRCh38')):
    cell=folder.name.split('_')[1];path=next(folder.glob('*.peaks.bed.gz'));provenance[path.name]=filehash(path)
    bed=out/(cell+'.fp.bed')
    with bed.open('w') as f:
        for k,cl,c,s,e in sorted(fps):
            if cl==cell: print(c,s,e,k,s,e,sep='\t',file=f)
    for a in intersect(path,bed):
        k=a[-3];s,e=map(int,a[-2:]);peaks.add((k,cell,s,e,a[0],int(a[1]),int(a[2]),a[3],a[4],a[5],a[6]))
    for r in rows(folder/'manifest.tsv'):assays.append((cell,r['target'],r['experiment'],r['file_accession']))
table('peak_pairs.tsv','id cell fp_start fp_end chrom start end TF experiment file peak_type',sorted(peaks))
table('assays.tsv','cell TF experiment file',assays)
(out/'input_provenance.json').write_text(json.dumps(dict(cells=cells,n_candidates=len(sources),n_fp_rows=len(fps),n_fp_variants=len({r[0] for r in fps}),n_peak_pairs=len(peaks),sha256=provenance),indent=2))
print(len(sources),len(fps),len(peaks))
