"""Calibrate preselected SNP-spanning K562 sites on a frozen sequence background."""
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from audit import annotate_dnase, load_panel
from genomewide_background_common import BASE, PFMS, ROOT, read, sha
from run_motif_perturbation_pilot import mutation

OLD = BASE / 'foodie23_hocomoco_jaspar_20261120'
OUT = Path(__file__).resolve().parent
FP = BASE / 'foodie_three_cell_20261020/input/K562_NDR_Called_Footprints.bed'
PROFILES = {
    'rs34651': ['TAF1.H14CORE.0.P.B'],
    'rs4783187': ['E2F1.H14CORE.0.P.B', 'E2F4.H14CORE.1.P.B', 'E2F6.H14CORE.0.P.B', 'E2F8.H14CORE.0.P.C'],
    'rs4783186': ['MA0741.1', 'MA1107.3'],
}
DNA = 'ACGT'


def matrices():
    result = {}
    for block in (OLD/'hoco.meme').read_text().split('\nMOTIF ')[1:]:
        title, header, *rows = block.splitlines()
        if title not in sum(PROFILES.values(), []):
            continue
        width = int(re.search(r'w=\s*(\d+)', header)[1])
        n = int(re.search(r'nsites=\s*(\d+)', header)[1])
        counts = np.array([line.split() for line in rows[:width]], float) * n
        result[title] = counts
    for block in PFMS.read_text().split('>')[1:]:
        title, *lines = block.splitlines()
        key = title.split()[0]
        if key in PROFILES['rs4783186']:
            result[key] = np.array([re.findall(r'[\d.]+', line[1:]) for line in lines if line.strip()], float).T
    assert len(result) == 7
    return {k: np.log2(4*(a+.5)/(a.sum(axis=1)[:,None]+2)) for k,a in result.items()}


def sites():
    rows, hits = [], []
    for folder in [OLD, OLD/'proxy_check']:
        for row in read(folder/'sites.tsv').itertuples():
            if row.rsid not in PROFILES:
                continue
            fa = (folder/'regions.fa').read_text().splitlines()
            s = fa[fa.index('>'+row.rsid+'_REF')+1]
            a = fa[fa.index('>'+row.rsid+'_ALT')+1]
            mid = len(s)//2
            assert s[:mid]+row.alt+s[mid+1:] == a and s[mid] == row.ref
            seq = s[mid-50:mid+51]
            lo, hi = map(int, row.footprint0.split('-'))
            rows.append(dict(rsid=row.rsid, chrom=row.chrom, pos0=row.pos-1, ref=row.ref, alt=row.alt,
                             variant_key=row.key[3:], seq=seq, gc_fraction=sum(x in 'GC' for x in seq[25:76])/51,
                             mutation=mutation(row.ref,row.alt), left=lo-row.pos+1, right=hi-row.pos+1))
        hits.append(read(folder/'spanning_FIMO_hits.tsv'))
    return pd.DataFrame(rows), pd.concat(hits)


def score(frame, pwm, inside):
    n, w = len(frame), len(pwm)
    lookup = np.zeros(256, np.uint8)
    lookup[list(map(ord,DNA))] = np.arange(4)
    seq = lookup[np.frombuffer(''.join(frame.seq).encode(), np.uint8)].reshape(n,101)
    alt = lookup[np.frombuffer(''.join(frame.alt).encode(), np.uint8)]
    ref = seq[:,50]
    best = np.full(n,-np.inf)
    result = np.full((n,4),np.nan)
    for offset in range(1-w,1):
        valid = ((frame.left <= offset) & (offset+w <= frame.right)).to_numpy() if inside else np.ones(n,bool)
        for strand, mat in enumerate([pwm, pwm[::-1,::-1]]):
            ref_score = mat[np.arange(w),seq[:,50+offset:50+offset+w]].sum(axis=1)
            delta = mat[-offset,alt]-mat[-offset,ref]
            top = ref_score + np.maximum(0,delta)
            take = valid & (top > best+1e-10)
            result[take] = np.column_stack([ref_score,delta,np.full(n,offset),np.full(n,strand)])[take]
            best[take] = top[take]
    return result


def run():
    targets, hits = sites()
    data = load_panel(targets.loc[targets.rsid.ne('rs4783186')])
    for t in targets.itertuples():
        observed = data.loc[data.variant_key.eq(t.variant_key)]
        if len(observed):
            assert observed.iloc[0].seq == t.seq and np.isclose(observed.iloc[0].gc_fraction,t.gc_fraction)
    fp = read(FP)
    data['left'],data['right'] = 1,0
    # Retain raw boundaries. All SNPs used in the analysis must have an unambiguous interval.
    for chrom, ids in data.groupby('chrom').groups.items():
        sub = fp.loc[fp.Chrom.eq(chrom)].sort_values('Start')
        starts,ends = sub.Start.to_numpy(),sub.End.to_numpy()
        positions = data.loc[ids,'pos0'].to_numpy()
        k = np.searchsorted(starts, positions, side='right')-1
        ok = (k>=0) & (positions<ends[k])
        assert not np.any(ok & (k>0) & (np.maximum.accumulate(ends)[np.maximum(k-1,0)]>positions))
        data.loc[ids[ok],'left'] = starts[k[ok]]-positions[ok]
        data.loc[ids[ok],'right'] = ends[k[ok]]-positions[ok]
    for t in targets.itertuples():
        exact = fp.loc[fp.Chrom.eq(t.chrom) & fp.Start.le(t.pos0) & fp.End.gt(t.pos0)]
        assert len(exact)==1 and (exact.Start.iloc[0]-t.pos0,exact.End.iloc[0]-t.pos0)==(t.left,t.right)
    annotate_dnase(targets)
    assert np.isfinite(targets.log_dnase).all()
    annotate_dnase(data)
    pwms = matrices()
    rows, selected, fg = [], [], []
    for ix, t in targets.iterrows():
        for key in PROFILES[t.rsid]:
            pwm = pwms[key]
            scale = pwm.max(axis=1).sum()
            target = score(targets.loc[[ix]],pwm,True)[0]
            h = hits.loc[hits.rsid.eq(t.rsid) & hits.profile.eq(key) & hits.start1.eq(t.pos0+target[2]+1) &
                         hits.strand.eq('+-'[int(target[3])])]
            assert len(h)==1 and abs(h.delta_bits.iloc[0]-target[1])<.01,(key,target,h)
            fg.append(dict(rsid=t.rsid,profile=key,delta=target[1],ref_bits=target[0],start1=int(h.start1.iloc[0]),
                           end1=int(h.end1.iloc[0]),strand=h.strand.iloc[0],target_log_dnase=t.log_dnase,target_gc=t.gc_fraction))
            base = data.loc[data.chrom.ne(t.chrom) & data.mutation.eq(t.mutation) &
                            (data.gc_fraction-t.gc_fraction).abs().le(2/51+1e-12) &
                            (data.log_dnase-t.log_dnase).abs().le(.5)].copy()
            for label in ['raw_FP','accessible']:
                sub = base.loc[base.right.gt(0)].copy() if label=='raw_FP' else base.copy()
                vals = score(sub,pwm,label=='raw_FP')
                sub['strength_diff'] = abs(vals[:,0]-target[0])/scale
                sub['delta'] = vals[:,1]
                sub = sub.loc[sub.strength_diff.le(.10+1e-12)].copy()
                sub['distance'] = ((sub.gc_fraction-t.gc_fraction)/(2/51))**2 + ((sub.log_dnase-t.log_dnase)/.5)**2 + (sub.strength_diff/.1)**2
                for ld in ['unit_r2_0.1','unit_r2_0.2']:
                    rep = sub.sort_values(['distance','variant_key']).drop_duplicates(ld)
                    tail = int((rep.delta.abs() >= abs(target[1])-1e-8).sum())
                    rows.append(dict(rsid=t.rsid,profile=key,background=label,ld=ld,delta=target[1],
                                     snps=len(sub),groups=len(rep),chromosomes=rep.chrom.nunique(),absolute_tail=tail,
                                     empirical_p=(tail+1)/(len(rep)+1) if len(rep) else None,
                                     median_abs_gc=(rep.gc_fraction-t.gc_fraction).abs().median(),
                                     median_abs_log_dnase=(rep.log_dnase-t.log_dnase).abs().median(),
                                     median_strength_diff=rep.strength_diff.median()))
                    selected.append(rep[['variant_key',ld,'distance','delta','gc_fraction','log_dnase','strength_diff']].rename(columns={ld:'group'}).assign(rsid=t.rsid,profile=key,background=label,ld=ld))
    for name, table in [('calibration.tsv',pd.DataFrame(rows)),('foreground.tsv',pd.DataFrame(fg)),('representatives.tsv.gz',pd.concat(selected))]:
        table.to_csv(OUT/name,sep='\t',index=False,mode='x')
    receipt = dict(panel=str(ROOT), panel_snps=len(data), target_missing_from_panel=['rs4783186'] if not data.rsid.eq('rs4783186').any() else [],
                   hashes={str(p):sha(p) for p in [FP,PFMS,OLD/'hoco.meme',OUT/'calibration.tsv',OUT/'foreground.tsv',OUT/'representatives.tsv.gz',Path(__file__)]})
    (OUT/'receipt.json').write_text(json.dumps(receipt,indent=2))
if __name__=='__main__':
    run()
