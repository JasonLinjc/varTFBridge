"""Enumerate modal FINEMAP credible sets before intersecting K562 annotations."""
import bisect
import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

BASE = Path('/__vartfbridge__/work')
PROJ = BASE/'varTFBridge'
ROOT = PROJ/'cs_member_review_20261104'
PROJECTION = PROJ/'foodie_erythroid14_projection_20261022'
FP = PROJ/'foodie_three_cell_20261020/input/K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz'
SCOPE = PROJ/'k562_noncoding_scope_audit_20261102/attempt2/all_K562_variant_scope.tsv'
PANEL = BASE/'finemap_gctb_foodie_ai_20261010/panel/traits'


def read(path):
    op = gzip.open if path.suffix=='.gz' else open
    with op(path,'rt') as f:
        yield from csv.DictReader(f,delimiter='\t')


def write(path, records):
    pd.DataFrame(records).to_csv(path,sep='\t',index=False)


def fp_index():
    idx=defaultdict(lambda:defaultdict(list))
    for r in read(FP):
        start,end=int(r['Start']),int(r['End'])
        for b in range(start//1000,(end-1)//1000+1):
            idx[r['Chrom']][b].append((start,end,r['footprint_id']))
    return idx


def credible(path):
    with path.open() as f:
        mass=float(next(f).split('=')[-1])
        for line in f:
            if line.startswith('index '):
                cols=line.split()
                break
        else:
            raise ValueError(f'Missing credible-set header in {path}')
        names=[c for c in cols if c.startswith('cred') and c[4:].isdigit()]
        sets={c:[] for c in names}
        for line in f:
            row=dict(zip(cols,line.split()))
            for name in names:
                if row[name] not in {'NA','nan','0'}:
                    sets[name].append((row[name],float(row['prob'+name[4:]])))
        return mass,sets


def trait(number):
    traits=[r['trait'] for r in read(PROJECTION/'input_audit/trait_method_qc.tsv')]
    name=traits[number]
    out=ROOT/'traits'/name
    out.mkdir(exist_ok=False)
    scope={r['variant_key']:r for r in read(SCOPE)}
    fp=fp_index()
    loci=[]
    sets=[]
    for loc in read(PROJECTION/'input_audit/locus_artifact_qc.tsv'):
        if loc['trait']!=name: continue
        locus=loc['locus_id']
        state='eligible'
        if loc['finemap_artifact_complete']!='True':state='incomplete'
        elif loc['kmax10_saturation_screen']!='False':state='saturation_or_unknown'
        chosen=None
        if state=='eligible':
            candidates=[]
            for p in (Path(loc['source_path'])/'finemap').glob('output.cred*'):
                with p.open() as f: mass=float(next(f).split('=')[-1])
                candidates.append((mass,-int(p.suffix[5:]),p))
            if candidates:
                _,_,chosen=max(candidates)
                mass,groups=credible(chosen)
                for group,members in groups.items():
                    if len(members)>1:
                        assert len(set(x for x,v in members))==len(members)
                        sets.append((locus,loc['scope'],chosen.suffix,mass,group,members))
            else:state='no_reported_CS'
        loci.append(dict(locus=locus,scope=loc['scope'],status=state,model=chosen.suffix if chosen else ''))
    want={(loc,rs) for loc,_,_,_,_,members in sets for rs,_ in members}
    lookup={}
    use=['rsid','locus_id','variant_key','reference_status','normalized_duplicate_key','low_ld_mac_lt20','finemap_pip']
    path=PANEL/name/'finemap_gctb_all.tsv.gz'
    ids={rs for _,rs in want}
    for chunk in pd.read_csv(path,sep='\t',usecols=use,dtype=str,keep_default_na=False,chunksize=150000):
        for x in chunk.loc[chunk.rsid.isin(ids)].itertuples(index=False):
            key=(x.locus_id,x.rsid)
            if key in want:
                if key in lookup: raise ValueError(f'Duplicate integrated row {key}')
                lookup[key]=x
    summaries=[];table=[]
    for loc,kind,model,mass,group,members in sets:
        flags=[]
        for rs,conditional in members:
            v=lookup.get((loc,rs))
            good=v is not None and v.reference_status=='reference_validated_normalized' and v.normalized_duplicate_key=='False' and v.low_ld_mac_lt20=='False' and 0<=float(v.finemap_pip)<=1
            key=v.variant_key if v else ''
            hits=[]; chain=False; ai=False; chip=False
            if good:
                chrom,pos,alleles=key.split(':');start=int(pos)-1; end=start+len(alleles.split('>')[0])
                hits=[i for s,e,i in fp['chr'+chrom][start//1000] if s<=start and end<=e]
                rec=scope.get(key,{})
                chain=bool(hits and rec.get('scope_state')=='in_scope' and rec.get('candidate_genes') and rec.get('usable_TF_components'))
                ai=bool(chain and rec.get('ai_status')=='multifamily_direction_concordant')
                chip=bool(ai and rec.get('verified_selected_ChIP_matching_TFs'))
            flags.append((good,bool(hits),chain,ai,chip))
            table.append(dict(trait=name,locus=loc,scope=kind,k=model,cs=group,rsid=rs,key=key,conditional_prob=conditional,
                pip=v.finemap_pip if v else '',qc=good,fp=';'.join(hits),audited_scope=scope.get(key,{}).get('scope_state','not_audited'),
                chain=chain,chain_ai=ai,chain_ai_chip=chip))
        summaries.append(dict(trait=name,locus=loc,scope=kind,k=model,model_mass=mass,cs=group,n=len(members),
               all_member_qc=all(f[0] for f in flags),n_fp=sum(f[1] for f in flags),
               n_audited_chain=sum(f[2] for f in flags),n_chain_ai=sum(f[3] for f in flags),n_chain_ai_chip=sum(f[4] for f in flags)))
    write(out/'sets.tsv.gz',summaries);write(out/'members.tsv.gz',table);write(out/'loci.tsv',loci)
    (out/'complete.json').write_text(json.dumps(dict(trait=name,loci=len(loci),sets=len(sets),members=len(table)))+'\n')


if __name__=='__main__':
    trait(int(sys.argv[1]))
