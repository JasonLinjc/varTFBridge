"""Collect all sharded observations by exact profile, register, strand, allele and cell."""
import csv
import gzip
import json
import sys
from collections import defaultdict, Counter
from pathlib import Path

primary=Path(sys.argv[1]);out=primary/'collection';out.mkdir(exist_ok=True)
def rows(path):
    op=gzip.open if path.suffix=='.gz' else open
    with op(path,'rt') as f:yield from csv.DictReader(f,delimiter='\t')
def dump(name,header,data):
    op=gzip.open if name.endswith('.gz') else open
    with op(out/name,'wt') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(data)
def join(xs):return ';'.join(sorted(set(xs)-{''}))
def span(s,e,l,h):
    return (l<s<h) if s==e else l<=s and e<=h
def strict(p):return p is not None and p<=1e-5
def group(r):
    if r['stage']=='peak':return (r['ctx'],r['profile'])
    return (r['ctx'],r['profile'])
def loc(r):
    return int(r['start0']),int(r['end0']),r['strand']
fields='fp_direct fp_boundary fp_near matched_near matched_direct matched_boundary cross_gain cross_loss bothbg_gain bothbg_loss no_assay_TF assayed_no_direct_peak_TF'.split()
book={};members=defaultdict(set);rsids=defaultdict(set);info={};cellmap={};controls=[];sources_in_branch=Counter()
profiles=json.loads((primary/'profiles.json').read_text())
genes=defaultdict(list)
for m,p in profiles.items():genes[p['tf']].append(m)
for r in rows(primary.parent/(primary.name+'_extra')/'input/historical_membership.tsv'):
    members[r['id']].update(r['sources'].split(';'))
def case_id(k,cell):
    return k in {'19_43774629_G_A','19_43774627_T_G','10_24569461_A_G','14_73697433_C_T'} or bool(rsids[k]&{'rs12740374','rs10133795','rs144204502','rs187500777','rs34651','rs4783187','rs3176334'})
def run(base,branch,edge_writer,pair_writer):
    src=base/'input'
    for r in rows(src/'candidate_sources.tsv'):
        k=r['id'];members[k].update(r['sources'].split(';'));rsids[k].update(r['rsid'].split(';'))
    sites=json.loads((base/'sites.json').read_text())
    pairs=json.loads((base/'pairs.json').read_text())
    panel=defaultdict(set)
    for f in ['assays.tsv','legacy_assays.tsv']:
        for r in rows(src/f):panel[r['cell']].add(r['TF'])
    fpmap=defaultdict(list);pg=defaultdict(list);assay_alias=defaultdict(set)
    for r in sites:
        key=(r['id'],r['cell'],int(r['start']),int(r['end']))
        assert key not in book
        book[key]={f:set() for f in fields+['peaks','targets','mapped_targets']}
        cellmap[r['cell']]=('ENCODE_IDR' if r['cell'] in ['K562','HepG2','GM12878'] else 'legacy_single_cell' if r['cell'] in panel else 'no_matched_panel')
        fpmap[r['context']].append(key)
    for r in pairs:
        key=(r['id'],r['cell'],int(r['fp_start']),int(r['fp_end']))
        pg[r['tf']].append((r,key))
        b=book[key];b['targets'].add(r['tf']);b['peaks'].add((r['file'],r['start'],r['end']))
        assay_alias[r['cell'],r['TF']].add(r['tf'])
        if r['tf'] in genes:b['mapped_targets'].add(r['tf'])
    assert len(list((base/'parts_reported_p').glob('*.tsv.gz')))==128
    for t in range(64):
        scans=[]
        for task in [t,t+64]:
            d=defaultdict(lambda:defaultdict(list))
            for r in rows(base/f'parts_reported_p/{task}.tsv.gz'):
                d[r['stage']][group(r)].append(r)
            scans.append(d)
        direct,uniform=scans
        for (fid,m),rr in direct['fp'].items():
            tf=profiles[m]['tf']
            for key in fpmap[fid]:
                b=book[key];l,h=key[2:]
                for x in rr:
                    s,e,_=loc(x);inside=span(s,e,l,h)
                    field='fp_direct' if inside and x['direct']=='1' else 'fp_boundary' if x['direct']=='1' else 'fp_near' if inside else None
                    if field:b[field].add(tf)
        for m in sorted(profiles)[t::64]:
            tf=profiles[m]['tf'];db=profiles[m]['db']
            for r,key in pg[tf]:
                k,cell,l,h=key;pk,vc=r['peak'],r['center'];pl,ph=int(r['start']),int(r['end'])
                _,pos,ref,alt=k.split('_');pos=int(pos)-1
                paired=len(ref)==len(alt) and alt!='NA'
                b=book[key]
                near=[]; refpeak=direct['peak'].get((pk,m),[])
                for x in refpeak:
                    s,e,st=loc(x)
                    if e<=pos or pos+len(ref)<=s:near.append(float(x['p']))
                if near:b['matched_near'].add(tf)
                summary=[];nominal=None;best_exact=None
                for bg,scan in enumerate(scans):
                    by=defaultdict(dict)
                    for x in scan['center'].get((vc,m),[]):
                        s,e,st=loc(x)
                        if not span(s,e,pl,ph):continue
                        # Distinct indel allele-space placements remain distinct.
                        register=(s,e,st) if paired else (s,e,st,x['allele'],x['allele_start0'],x['allele_end0'])
                        by[register][x['allele']]=(float(x['p']),float(x['score']))
                    summary.append(by)
                direct_regs=set()
                for z in set(summary[0])|set(summary[1]):
                    s,e,st=z[:3];inside=span(s,e,l,h)
                    if not inside and not (s<h and e>l):continue
                    a,u=summary[0].get(z,{}),summary[1].get(z,{})
                    pr=a.get('R',(None,None))[0];pa=a.get('A',(None,None))[0]
                    ur=u.get('R',(None,None))[0];ua=u.get('A',(None,None))[0]
                    pp=[v for v in [pr,pa] if v is not None]
                    if inside and pp and (nominal is None or min(pp)<nominal):
                        nominal=min(pp);best_exact=(s,e,st,pr,pa)
                    if not any(strict(p) for p in [pr,pa,ur,ua]):continue
                    if strict(pr) or strict(pa):
                        direct_regs.add(z)
                        b['matched_direct' if inside else 'matched_boundary'].add(tf)
                    def direction(ref,alt):
                        if not paired or ref is None or alt is None:return ''
                        return 'gain' if strict(alt) and not strict(ref) else 'loss' if strict(ref) and not strict(alt) else ''
                    direction_a=direction(pr,pa);direction_u=direction(ur,ua)
                    if inside and direction_a:
                        b['cross_'+direction_a].add(tf)
                        if direction_a==direction_u:b['bothbg_'+direction_a].add(tf)
                    rec=[k,cell,l,h,tf,m,profiles[m]['species'],s,e,st,inside,pr,pa,ur,ua,direction_a,direction_u,
                         r['experiment'],r['file'],pl,ph,cellmap[cell]]
                    edge_writer.writerow(rec)
                    if case_id(k,cell) and cell in ['K562','HepG2']:controls.append(rec)
                # At an SNV the only peak hits that can change cover its base.
                alt_peak='NA';ref_span=len(refpeak)-len(near)
                if len(ref)==len(alt)==1 and alt!='NA':
                    nref=sum(strict(x.get('R',(None,None))[0]) for x in summary[0].values())
                    nalt=sum(strict(x.get('A',(None,None))[0]) for x in summary[0].values())
                    assert nref==ref_span,(k,m,r['peak'],nref,ref_span)
                    alt_peak=len(near)+nalt
                # Track every cognate profile/peak, including tested negatives.
                pair_writer.writerow([k,cell,l,h,tf,m,r['experiment'],r['file'],pl,ph,len(refpeak),alt_peak,len(near),len(direct_regs),
                                      *(best_exact or ('','','','',''))])
    for r in sites:
        key=(r['id'],r['cell'],int(r['start']),int(r['end']));b=book[key];cell=r['cell']
        available=panel[cell] | {x for t in panel[cell] for x in assay_alias[cell,t]}
        if cellmap[cell]!='no_matched_panel':
            b['no_assay_TF']=b['fp_direct']-available
            b['assayed_no_direct_peak_TF']=(b['fp_direct']&available)-b['matched_direct']
    info[branch]=dict(fp_rows=len(sites),input_keys=sum(1 for _ in rows(src/'candidate_sources.tsv')),peak_pairs=len(pairs))
edgehead='id cell fp_start0 fp_end0 TF profile profile_species motif_start0 motif_end0 strand fully_inside_fp ref_p alt_p uniform_ref_p uniform_alt_p NRDB_crossing uniform_crossing experiment file peak_start0 peak_end0 chip_source'.split()
pairhead='id cell fp_start0 fp_end0 TF profile experiment file peak_start0 peak_end0 strict_REF_peak_hits strict_ALT_peak_hits_SNV strict_REF_nonspanning_hits strict_direct_registers_in_or_across_fp best_inside_start0 best_inside_end0 best_inside_strand best_inside_REF_p best_inside_ALT_p'.split()
with gzip.open(out/'matched_direct_alleles.tsv.gz','wt') as ef,gzip.open(out/'peak_profile_tests.tsv.gz','wt') as pf:
    ew=csv.writer(ef,delimiter='\t',lineterminator='\n');pw=csv.writer(pf,delimiter='\t',lineterminator='\n');ew.writerow(edgehead);pw.writerow(pairhead)
    for suffix in ['','_extra','_held']:
        run(Path(str(primary)+suffix),suffix or 'atlas',ew,pw)
dump('case_alleles.tsv.gz',edgehead,controls)
def panel(k):
    a=members[k]
    return 'atlas984' if any('all984.tsv' in s for s in a) else 'core210' if any('all_210_evidence' in s for s in a) else 'other'
head='id rsid sources cohort cell chrom fp_start0 fp_end0 chip_source peak_count peak_TFs TFs_with_profile'.split()+fields+['status']
tab=[]; bycell=defaultdict(list);byvar=defaultdict(list)
for key,b in sorted(book.items()):
    k,cell,s,e=key
    state='reference_only_unresolved_ALT' if k.endswith('_NA') else 'matched_direct_both_background_crossing' if b['bothbg_gain'] or b['bothbg_loss'] else 'matched_direct_strict' if b['matched_direct'] else 'matched_boundary_spanning' if b['matched_boundary'] else 'cognate_peak_nearby_only' if b['matched_near'] else 'no_matched_chip_panel' if cellmap[cell]=='no_matched_panel' else 'no_overlapping_peak' if not b['peaks'] else 'peak_targets_without_cognate_matrix' if not b['mapped_targets'] else 'no_strict_direct_cognate_hit'
    tab.append([k,join(rsids[k]),join(members[k]),panel(k),cell,'chr'+k.split('_')[0],s,e,cellmap[cell],(len(b['peaks']) if cellmap[cell]!='no_matched_panel' else 'NA'),join(b['targets']),join(b['mapped_targets']),*(join(b[x]) for x in fields),state])
    if not k.endswith('_NA'):
        bycell[cell].append((key,b));byvar[k].append((cell,b))
dump('footprint_ledger.tsv.gz',head,tab)
def counts(group):
    return [len(group),len({x[0] for x in group}),sum(bool(b['fp_direct']) for _,b in group),sum(bool(b['peaks']) for _,b in group),sum(bool(b['matched_direct']) for _,b in group),sum(bool(b['bothbg_gain']|b['bothbg_loss']) for _,b in group)]
dump('cell_summary.tsv','cell chip_source variant_fp_rows variants strict_fp_direct_rows peak_overlap_rows matched_strict_direct_rows matched_both_bg_crossing_rows'.split(),
     ([cell,cellmap[cell],*counts([((k[0],),b) for k,b in rr])[:3],*(counts([((k[0],),b) for k,b in rr])[3:] if cellmap[cell]!='no_matched_panel' else ['NA']*3)] for cell,rr in sorted(bycell.items())))
def selected(rr,field):return join(f'{c}/{t}' for c,b in rr for t in b[field])
dump('variant_summary.tsv','id rsid cohort sources fp_rows cells strict_FP_spanning matched_peak_direct two_bg_gain two_bg_loss'.split(),
     ([k,join(rsids[k]),panel(k),join(members[k]),len(rr),join(c for c,b in rr),selected(rr,'fp_direct'),selected(rr,'matched_direct'),selected(rr,'bothbg_gain'),selected(rr,'bothbg_loss')] for k,rr in sorted(byvar.items())))
def subset(k):return [b for c,b in byvar[k] if cellmap[c]=='ENCODE_IDR']
def metric(ks):
    return {'N':len(ks),'matched_direct_all':sum(any(b['matched_direct'] for c,b in byvar[k]) for k in ks),
            'matched_direct_IDR':sum(any(b['matched_direct'] for b in subset(k)) for k in ks),
            'both_bg_all':sum(any(b['bothbg_gain'] or b['bothbg_loss'] for c,b in byvar[k]) for k in ks),
            'both_bg_IDR':sum(any(b['bothbg_gain'] or b['bothbg_loss'] for b in subset(k)) for k in ks)}
stats=dict(branches=info,profiles=len(profiles),total=metric(list(byvar)),atlas=metric([k for k in byvar if panel(k)=='atlas984']),core210=metric([k for k in byvar if any('all_210_evidence' in s for s in members[k])]),resolved_fp_rows=sum(len(x) for x in byvar.values()),resolved_footprints=len({(c,k.split('_')[0],s,e) for k,c,s,e in book if not k.endswith('_NA')}),held_fp_rows=sum(k.endswith('_NA') for k,c,s,e in book),held_anchors=len({k for k,c,s,e in book if k.endswith('_NA')}))
(out/'counts.json').write_text(json.dumps(stats,indent=2));print(stats)
