"""Compare four MRV members without preselecting them on footprint or AI."""
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from audit_multimember_cs_panel import PROJ, ROOT, PANEL, PROJECTION, read, write, credible, FP
from prepare_mrv_cs_ai import LOCUS, IDS
sys.path.insert(0,str(PROJECTION/'code'))
from run_motif_perturbation_pilot import load_pwms, score_batch

SMALL = ROOT/'small'
PFMS = Path('/__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt')


def main():
    seqs=json.loads(gzip.open(ROOT/'inputs/sequences.json.gz','rt').read())
    snps={r['gwfm_ids']:r for r in seqs}
    positions={rs:int(r['match_key'].split(':')[1]) for rs,r in snps.items()}
    chip=json.loads((PROJ/'k562_noncoding_scope_audit_20261102/attempt2/chip_coverage.json').read_text())
    peaks={rs:set() for rs in IDS}; hits=[]
    for m in chip['tested_files']:
        p=Path(m['path'])
        assert hashlib.md5(p.read_bytes()).hexdigest()==m['md5']
        with gzip.open(p,'rt') as f:
            for line in f:
                if not line.startswith('chr14\t'):continue
                chrom,start,end,*rest=line.split()
                for rs,pos in positions.items():
                    if int(start)<=pos-1<int(end):
                        peaks[rs].add(m['tf'])
                        hits.append(dict(rsid=rs,TF=m['tf'],file=m['file'],start0=start,end0=end))
    write(SMALL/'chip_hits.tsv',hits)
    fps={rs:[] for rs in IDS}
    for x in read(FP):
        if x['Chrom']=='chr14':
            for rs,pos in positions.items():
                if int(x['Start'])<=pos-1<int(x['End']):fps[rs].append(x)
    genemap=PROJ/'foodie_three_cell_projection_20261021/results_v2/identity/motif_identity.tsv'
    ident={r['motif_id']:r for r in read(genemap) if r['identity_status']=='resolved'}
    pwms=load_pwms(PFMS,ident)
    expr={r['gene_id']:min(float(r['rep1']),float(r['rep2'])) for r in read(PROJECTION/'results/scaffold/K562.gene_expression.tsv.gz')}
    motifs=[]
    for key,pwm in pwms.items():
        mat=score_batch([r['long']['ref'][1057-64:1057+65] for r in seqs],[r['alt'] for r in seqs],pwm)
        for seq,score in zip(seqs,mat):
            rs=seq['gwfm_ids'];frac=max(score[:2])/pwm.max(axis=1).sum()
            if abs(score[3])<.1 or frac<.5:continue
            sym=ident[key]['human_tf_symbols']
            start=positions[rs]-1+round(score[4]-(len(pwm)-1)/2);end=start+len(pwm)
            expressed=all(expr.get(g,-1)>=1 for g in ident[key]['human_ensembl_ids'].split(';'))
            motifs.append(dict(rsid=rs,motif_id=key,TF=sym,ref_score=score[0],alt_score=score[1],modulation=score[3],binding_fraction=frac,
               expressed_both=expressed,start0=start,end0=end,complete_in_fp=any(int(v['Start'])<=start and end<=int(v['End']) for v in fps[rs]),
               all_component_peaks=all(t in peaks[rs] for t in sym.split('::'))))
    write(SMALL/'spanning_motif_hits.tsv',motifs)
    links=[]
    for x in read(PROJ/'foodie_three_cell_20261020/resources_v2/input/ENCFF976OKL.bed.gz'):
        if x['#chr']!='chr14':continue
        for rs,pos in positions.items():
            if int(x['start'])<=pos-1<int(x['end']):
                links.append(dict(rsid=rs,element=x['name'],gene=x['TargetGene'],score=float(x['Score']),
                    expressed=expr.get(x['TargetGeneEnsemblID'].split('.')[0],-1)>=1))
    write(SMALL/'re2g_links.tsv',links)
    runs=sorted((PROJ/'manuscript_evidence_audit_20261102/runs_v2/rs10133795').glob('k*_rep*'))
    assert len(runs)==6
    snp_pips=[]; sets=[]
    for d in [LOCUS/'finemap']+runs:
        label='original' if d.parent==LOCUS else d.name
        f=pd.read_csv(d/'output.snp',sep=r'\s+',usecols=['rsid','prob'])
        for v in f.loc[f.rsid.isin(IDS)].itertuples(): snp_pips.append(dict(run=label,rsid=v.rsid,pip=v.prob))
        for p in sorted(d.glob('output.cred*')):
            mass,groups=credible(p); group=next(((g,v) for g,v in groups.items() if 'rs10133795' in dict(v)),None)
            if group:
                for rs in IDS:
                    sets.append(dict(run=label,k=int(p.suffix[5:]),model_mass=mass,cs=group[0],rsid=rs,
                        member=rs in dict(group[1]),within_set_prob=dict(group[1]).get(rs,None)))
    write(SMALL/'pip_by_run.tsv',snp_pips);write(SMALL/'membership_by_run.tsv',sets)
    names=(LOCUS/'ld.snplist').read_text().splitlines(); idx={names.index(rs):rs for rs in IDS}
    with (LOCUS/'ld.ld').open() as f:
        matrix=[]
        for i,line in enumerate(f):
            if i in idx:
                values=line.split()
                for k,rs in idx.items():
                    matrix.append(dict(rsid=idx[i],partner=rs,signed_r_input_A1=float(values[k]),r2=float(values[k])**2))
            if i>=max(idx):break
    write(SMALL/'local_LD.tsv',matrix)
    integrated=pd.read_csv(ROOT/'four_genetics.tsv',sep='\t',keep_default_na=False)
    assert len(integrated)==4 and set(integrated.rsid)==IDS
    comparison=[]
    for v in integrated.itertuples():
        rs=v.rsid; assert v.variant_key==snps[rs]['match_key']
        scored=[m for m in motifs if m['rsid']==rs and m['expressed_both']]
        qualified=sorted({m['TF'] for m in scored if m['complete_in_fp'] and m['all_component_peaks']})
        pp=[r['pip'] for r in snp_pips if r['rsid']==rs and r['run']!='original']
        assert len(pp)==6
        out=dict(rsid=rs,key=v.variant_key,gwas_beta_alt=v.gwas_beta_alt,original_pip=v.finemap_pip,pip_min=min(pp),pip_max=max(pp),
            GCTB_pip=v.gctb_PIP,GCTB_variant_R=v.gctb_GelmanRubin_R,low_MAC=v.low_ld_mac_lt20,reference_status=v.reference_status,
            finemap_variant_qc=(str(v.low_ld_mac_lt20)=='False' and v.reference_status=='reference_validated_normalized'),
            k1_member=all(x['member'] for x in sets if x['rsid']==rs and x['k']==1),
            k2_member=all(x['member'] for x in sets if x['rsid']==rs and x['k']==2),
            footprint=';'.join(x['footprint_id'] for x in fps[rs]),expressed_motif_pass_n=len(scored),
            expressed_motif_TFs=';'.join(sorted({m['TF'] for m in scored})),chip_peaks=';'.join(sorted(peaks[rs])),
            in_FP_motif_matching_chip=';'.join(qualified),
            all_re2g_links=';'.join(f"{x['gene']}:{x['score']:.3f}" for x in links if x['rsid']==rs))
        comparison.append(out)
    write(SMALL/'four_member_evidence.tsv',comparison)
    print(json.dumps(dict(tested_chip_files=len(chip['tested_files']),tested_motifs=len(pwms),variants=len(comparison))))
    (SMALL/'pilot_coverage.json').write_text(json.dumps(dict(tested_chip_files=len(chip['tested_files']),tested_motifs=len(pwms),variants=len(comparison),
        input_LD_allele='A1; r2 orientation invariant',representative_scope='six search repeats plus original; conditional CS probability is distinct from marginal SNP PIP')))


if __name__=='__main__':
    main()
