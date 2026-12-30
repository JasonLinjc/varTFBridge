#!/usr/bin/env python3
"""Read-only chain-strand/LD audit, with optional SSH execution from local code."""
import argparse
import base64
import gzip
import hashlib
import io
import json
from pathlib import Path
import struct
import subprocess
import sys

import numpy as np
import pandas as pd


def segments(data):
    result=[]
    for line in gzip.decompress(data).decode().splitlines():
        fields=line.split()
        if not fields:
            continue
        if fields[0]=='chain':
            _,score,tc,tsize,tstrand,tstart,tend,qc,qsize,qs,qstart,qend,cid=fields
            t,q=int(tstart),int(qstart)
            active=tc in ['chr6','chr11'] and qc==tc and tstrand=='+'
        else:
            size=int(fields[0])
            if active:
                result.append((int(tc[3:]),t,t+size,int(qsize),q,qs))
            if len(fields)==3:
                t+=size+int(fields[1]); q+=size+int(fields[2])
    return result


def subset(path,key,ids):
    pieces=[]
    for df in pd.read_csv(path,sep=r'\s+',chunksize=250000):
        rows=df.loc[df[key].isin(ids)]
        if len(rows): pieces.append(rows.copy())
    return pd.concat(pieces,ignore_index=True)


def clean(value):
    if isinstance(value,dict): return {k:clean(v) for k,v in value.items()}
    if isinstance(value,(tuple,list)): return [clean(v) for v in value]
    if isinstance(value,float) and not np.isfinite(value): return None
    return value


def ld_screen(root,block,df,flip):
    """Project z scores onto stored eigenvectors; descriptive, not a formal test."""
    path=root/f'references/hg19/block{block}.eigen.bin'
    with path.open('rb') as handle:
        m,k,total,cutoff=struct.unpack('<iiff',handle.read(16))
        eigen=np.fromfile(handle,dtype='<f4',count=k)
    assert m==len(df) and path.stat().st_size==16+4*k+4*m*k
    U=np.memmap(path,dtype='<f4',offset=16+4*k,shape=(m,k),order='F',mode='r')
    z=(df.b_aligned/df.se_imp).to_numpy(dtype=np.float32)
    corrected=z.copy(); corrected[flip.to_numpy()]*=-1
    # Full retained eigenbasis projection. Compute in column batches so peak
    # temporary memory stays bounded; no full LD matrix or inversion is built.
    projected=np.zeros((m,2),dtype=np.float64)
    diagonal=np.zeros(m,dtype=np.float64)
    norm_errors=[]
    Z=np.column_stack([z,corrected])
    for start in range(0,k,128):
        V=np.array(U[:,start:start+128],dtype=np.float64)
        weights=eigen[start:start+128].astype(float)
        projected+=V@(V.T@Z)
        diagonal+=(V*V)@weights
        norm_errors.extend(np.abs(np.sum(V*V,axis=0)-1).tolist())
    residual=Z-projected
    result=dict(m=m,k=k,cutoff=cutoff,eigen_min=float(eigen.min()),eigen_max=float(eigen.max()),
                eigen_positive=bool((eigen>0).all()),max_column_norm_error=max(norm_errors),
                retained_trace_fraction=float(eigen.sum(dtype=float)/total),
                lowrank_diagonal_min=float(diagonal.min()),lowrank_diagonal_max=float(diagonal.max()),
                flipped_for_diagnostic_only=int(flip.sum()),
                residual_rms_before=float(np.sqrt(np.mean(residual[:,0]**2))),
                residual_rms_after=float(np.sqrt(np.mean(residual[:,1]**2))))
    suspect=np.flatnonzero(flip.to_numpy())
    # Up to eight strongest affected variants, each with its strongest LD partner.
    anchors=suspect[np.argsort(np.abs(z[suspect]))[-8:]] if len(suspect) else np.argsort(np.abs(z))[-4:]
    correlations=np.zeros((m,len(anchors)),dtype=np.float64)
    for start in range(0,k,128):
        V=np.array(U[:,start:start+128],dtype=np.float64)
        correlations+=(V*eigen[start:start+128])@V[anchors,:].T
    pairs=[]
    for col,a in enumerate(anchors):
        r=correlations[:,col]/np.sqrt(diagonal*diagonal[a]); r[a]=0
        b=int(np.argmax(np.abs(r)))
        pairs.append(dict(snp1=df.ID.iloc[a],snp2=df.ID.iloc[b],r_lowrank=float(r[b]),
                          z1_before=float(z[a]),z2_before=float(z[b]),
                          z1_after=float(corrected[a]),z2_after=float(corrected[b]),
                          abs_contrast_before=float(abs(z[a]-np.sign(r[b])*z[b])),
                          abs_contrast_after=float(abs(corrected[a]-np.sign(r[b])*corrected[b]))))
    result['selected_ld_pairs']=pairs
    del U
    return result


def main(root,chain):
    targets={369,370,371,617,618,619}
    print('Reading paired coordinate references',file=sys.stderr,flush=True)
    parts=[]
    newreader=pd.read_csv(root/'references/hg38/snp.info',sep=r'\s+',chunksize=250000)
    for old in pd.read_csv(root/'references/hg19/snp.info',sep=r'\s+',chunksize=250000):
        new=next(newreader)
        assert np.array_equal(old.ID,new.ID)
        hit=old.Block.isin(targets)
        part=old.loc[hit].copy(); part['pos38']=new.loc[hit,'PhysPos']
        parts.append(part)
    df=pd.concat(parts,ignore_index=True)
    pos0=df.PhysPos.to_numpy()-1; pos38=df.pos38.to_numpy()-1
    match=np.zeros(len(df),dtype=int); negative=np.zeros(len(df),dtype=int)
    for chrom,start,end,qsize,qstart,strand in segments(chain):
        idx=np.flatnonzero((df.Chrom.to_numpy()==chrom)&(pos0>=start)&(pos0<end))
        projected=qstart+pos0[idx]-start
        if strand=='-': projected=qsize-1-projected
        valid=idx[projected==pos38[idx]]
        match[valid]+=1
        if strand=='-': negative[valid]+=1
    df['chain_matches']=match; df['negative_strand']=(negative==1)&(match==1)
    print('Matching original and fitted GWAS inputs',file=sys.stderr,flush=True)
    ids=set(df.ID)
    for label,path in [('imp',root/'imputed/MCH.imputed.ma'),('orig',root/'input_ma/MCH.gwas.ma')]:
        frame=subset(path,'SNP',ids).rename(columns={c:c+'_'+label for c in ['SNP','A1','A2','freq','b','se','p','N']})
        df=df.merge(frame,left_on='ID',right_on='SNP_'+label,how='left',validate='one_to_one')
        same=(df.A1==df['A1_'+label])&(df.A2==df['A2_'+label])
        df['b_aligned_'+label]=np.where(same,df['b_'+label],-df['b_'+label])
        df['f_aligned_'+label]=np.where(same,df['freq_'+label],1-df['freq_'+label])
    df['b_aligned']=df.b_aligned_imp
    df['palindromic']=(df.A1+df.A2).isin(['AT','TA','CG','GC'])
    df['snv']=(df.A1.str.len()==1)&(df.A2.str.len()==1)
    df['orig_present']=df.N_orig.notna()
    df['unchanged']=df.orig_present & np.isclose(df.b_aligned_imp,df.b_aligned_orig,rtol=2e-5,atol=1e-9) & np.isclose(df.f_aligned_imp,df.f_aligned_orig,rtol=2e-5,atol=1e-7)
    df['af_diff']=(df.f_aligned_imp-df.A1Freq).abs()
    df['af_diff_after_flip']=(1-df.f_aligned_imp-df.A1Freq).abs()
    skept=set(pd.read_csv(root/'results/MCH_hg19.skepticalSNPs',sep=r'\s+',header=None)[1])
    df['skeptical']=df.ID.isin(skept)
    report=dict(chain_sha256=hashlib.sha256(chain).hexdigest(),blocks={})
    for block,sub in df.groupby('Block'):
        sub=sub.sort_values('Index').reset_index(drop=True)
        mask=sub.negative_strand&sub.palindromic&sub.unchanged
        outliers=sub.af_diff>.2
        report['blocks'][str(block)]=dict(n=len(sub),nonunique_or_missing_chain=int((sub.chain_matches!=1).sum()),
            negative_strand=int(sub.negative_strand.sum()), negative_snv=int((sub.negative_strand&sub.snv).sum()),
            negative_palindromic_original=int((sub.negative_strand&sub.palindromic&sub.orig_present).sum()),
            negative_palindromic_unchanged=int(mask.sum()),
            negative_nonpalindromic_snv_original=int((sub.negative_strand&sub.snv&~sub.palindromic&sub.orig_present).sum()),
            frequency_outliers=int(outliers.sum()), outliers_negative_palindromic=int((outliers&sub.negative_strand&sub.palindromic).sum()),
            flipped_subset_skeptical=int((mask&sub.skeptical).sum()),
            flipped_subset_af_median_before=float(sub.loc[mask,'af_diff'].median()),
            flipped_subset_af_median_after=float(sub.loc[mask,'af_diff_after_flip'].median()),
            examples=sub.loc[mask].nlargest(5,'af_diff')[['ID','PhysPos','pos38','A1','A2','A1Freq','f_aligned_imp','af_diff','af_diff_after_flip','skeptical']].to_dict('records'))
        print(f'Checking stored LD eigenbasis for block {block}',file=sys.stderr,flush=True)
        report['blocks'][str(block)]['ld_screen']=ld_screen(root,block,sub,mask)
    print(json.dumps(clean(report),indent=2,allow_nan=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--chain',type=Path)
    p.add_argument('--host')
    p.add_argument('--remote',action='store_true')
    args=p.parse_args()
    if args.remote:
        main(args.root,base64.b64decode(__chain_gz_b64))
    elif args.host:
        data=args.chain.read_bytes()
        source='__chain_gz_b64 = '+repr(base64.b64encode(data).decode())+'\n'+Path(__file__).read_text()
        command=['ssh','-o','BatchMode=yes','-o','ConnectTimeout=10','-o','ControlMaster=no','-o','ControlPath=none',args.host,
                 'OPENBLAS_NUM_THREADS=1 /__vartfbridge__/shared/software/Miniconda3/bin/python - --remote --root '+str(args.root)]
        subprocess.run(command,input=source,text=True,check=True)
    else:
        main(args.root,args.chain.read_bytes())
