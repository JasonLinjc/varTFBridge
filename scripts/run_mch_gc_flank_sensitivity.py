#!/usr/bin/env python3
"""Additive GC-definition sensitivity; fixed motif/MAF/binding/genetic criteria."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta

from assess_mch_cre_ld_feasibility import BASE, NETWORK, OLD, FASTA, read, save, sha, write_json, mutation, smd
from run_motif_perturbation_pilot import load_pwms

SOURCE = BASE/'mch_dnase_exchangeability_20261102'
GENOME = BASE/'foodie_genomewide_background_20261021'
PFMS = Path('/__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt')
GC_NAMES = ['gc51', 'gc51_flank', 'gc101', 'gc101_flank', 'gc201', 'gc201_flank']
GC_LIMIT = 2/51


def gc_features(sequences, offsets, widths):
    """Reference-oriented motif span; remove its overlap with each centered window."""
    encoded = np.frombuffer(b''.join(s.encode() for s in sequences), dtype=np.uint8).reshape(-1, 201)
    gc = (encoded == ord('G')) | (encoded == ord('C'))
    canonical = gc | (encoded == ord('A')) | (encoded == ord('T'))
    prefix_gc = np.pad(np.cumsum(gc, axis=1, dtype=np.int16), ((0, 0), (1, 0)))
    prefix_ok = np.pad(np.cumsum(canonical, axis=1, dtype=np.int16), ((0, 0), (1, 0)))
    start_float = 100+offsets-(widths-1)/2
    np.testing.assert_allclose(start_float, np.rint(start_float), atol=1e-12)
    start = np.rint(start_float).astype(int)
    end = start+widths
    assert ((start<=100)&(end>100)&(start>=0)&(end<=201)).all()
    ix = np.arange(len(encoded))
    result = dict(motif_start_relative=start-100, motif_width=widths)
    for width in [51, 101, 201]:
        left, right = 100-width//2, 101+width//2
        total_gc = prefix_gc[:, right]-prefix_gc[:, left]
        total_ok = prefix_ok[:, right]-prefix_ok[:, left]
        result[f'gc{width}'] = np.where(total_ok==width, total_gc/width, np.nan)
        cut_left, cut_right = np.maximum(left, start), np.minimum(right, end)
        retained = width-(cut_right-cut_left)
        flank_gc = total_gc-(prefix_gc[ix, cut_right]-prefix_gc[ix, cut_left])
        flank_ok = total_ok-(prefix_ok[ix, cut_right]-prefix_ok[ix, cut_left])
        result[f'gc{width}_flank'] = np.where((flank_ok==retained)&(retained>0), flank_gc/retained, np.nan)
        result[f'gc{width}_flank_bases'] = retained
    return pd.DataFrame(result)


def select_controls(ids, features, target, ld, max_groups=20):
    distance = np.sum(((features[ids]-features[target])/np.array([.02, GC_LIMIT, .1]))**2, axis=1)
    chosen = {}
    for j in ids[np.argsort(distance, kind='stable')]: chosen.setdefault(ld[j], j)
    return np.array(list(chosen.values())[:max_groups], dtype=int)


def main(out):
    out.mkdir(parents=True, exist_ok=False)
    inputs = {}
    def track(p):
        inputs[str(p)] = sha(p)
        return p
    def verified(folder, name):
        receipt = json.loads(track(folder/'COMPLETE.json').read_text())
        assert sha(track(folder/name)) == receipt['outputs'][name]
        return folder/name
    events = read(track(SOURCE/'motif/audit_v2/target_identity.tsv'))
    events = events.loc[events.nonzero_modulation & events.positive_pwm_binding]
    assert len(events)==4 and events.target.nunique()==3
    previous = read(verified(SOURCE/'motif/results', 'motif_expansion_feasibility.tsv'), dtype={'ld_threshold':str})
    programs = read(track(NETWORK/'programs.tsv')).set_index('human_tf_symbols')
    parts, seqs = [], []
    for chromosome in range(1, 23):
        folder = GENOME/'prepared'/f'chr{chromosome}'
        d = read(verified(folder, 'variants.tsv.gz'))
        units = read(verified(GENOME/'ld'/f'chr{chromosome}', 'variant_units.tsv.gz')).set_index('variant_key')
        for threshold in ['0.1', '0.2']: d['ld_'+threshold] = d.variant_key.map(units['unit_r2_'+threshold])
        parts.append(d)
        seqs.append(np.load(verified(folder, 'sequences.npy')))
    universe = pd.concat(parts, ignore_index=True)
    cached = pd.Series(np.concatenate(seqs), index=universe.variant_key)
    universe = universe.set_index('variant_key')
    ann = read(verified(GENOME/'annotations/MCH', 'annotated_gwas.tsv.gz')).set_index('variant_key')
    initial = read(verified(SOURCE/'motif/results', 'p0064_scores.tsv.gz'))
    data = universe.loc[initial.variant_key].reset_index()
    assert len(data)==172426 and data.K562_SNP_DNase.all()
    a = ann.loc[data.variant_key].reset_index()
    data['maf'] = a.maf.to_numpy()
    fasta_stat = dict(path=str(FASTA), size=FASTA.stat().st_size, mtime_ns=FASTA.stat().st_mtime_ns)
    track(Path(str(FASTA)+'.fai'))
    fasta = Fasta(str(FASTA), as_raw=True, sequence_always_upper=True, rebuild=False)
    sequences = []
    for r in data.itertuples():
        assert r.pos0>=100 and r.pos0+101<=len(fasta[r.chrom])
        seq = str(fasta[r.chrom][r.pos0-100:r.pos0+101])
        assert len(seq)==201 and seq[100]==r.ref and seq[50:151]==cached.loc[r.variant_key]
        sequences.append(seq)
    fasta.close()
    np.save(out/'reference_context_201.npy', np.array(sequences, dtype='U201'))
    save(data[['variant_key','rsid','chrom','pos0','ref','alt','maf','ld_0.1','ld_0.2']],out/'variant_context_index.tsv.gz')
    wanted = set(';'.join(programs.loc[events.program.unique(), 'motif_ids']).split(';'))
    pwms = load_pwms(track(PFMS), wanted)
    motif_width = {key:len(value) for key,value in pwms.items()}
    old = read(track(OLD/'prepared/accessible_variants.tsv.gz')).set_index('variant_key')
    regions = read(track(OLD/'prepared/regions.tsv'))
    regions['chrom'] = 'chr'+regions.chrom.astype(str)
    cres = read(track(BASE/'mch_cre_ld_feasibility_20261102/noncoding/results/cre_inventory.tsv.gz'))
    substitution = np.array([mutation(r,alt) for r,alt in zip(data.ref,data.alt)])
    indices = pd.Series(data.index,index=data.variant_key)
    summaries, selections, leaveouts, coverage, target_rows, correlations, reproduction = [],[],[],[],[],[],[]
    for program, pe in events.groupby('program',sort=False):
        program_index = int(programs.loc[program,'program_index'])
        scores = read(verified(SOURCE/'motif/results',f'p{program_index:04d}_scores.tsv.gz'))
        assert scores.variant_key.equals(data.variant_key)
        widths = scores.selected_motif_id.map(motif_width).to_numpy(int)
        gc = gc_features(sequences,scores.center_offset.to_numpy(),widths)
        np.testing.assert_allclose(gc.gc51,data.gc_fraction,atol=1e-12,rtol=0)
        gc.insert(0,'variant_key',data.variant_key)
        save(gc,out/f'p{program_index:04d}_gc_features.tsv.gz')
        for gcname in GC_NAMES:
            use=scores.joint_DNase & gc[gcname].notna()
            correlations.append(dict(program=program,gc_definition=gcname,n=int(use.sum()),
                binding_spearman=float(gc.loc[use,gcname].corr(scores.loc[use,'binding_fraction'],method='spearman'))))
        for event in pe.itertuples():
            i=int(indices[event.target])
            for name in GC_NAMES:
                target_rows.append(dict(program=program,method=event.method,target=event.target,rsid=event.rsid,
                    gc_definition=name,gc=float(gc[name].iloc[i]),motif_width=int(widths[i]),
                    motif_start_relative=int(gc.motif_start_relative.iloc[i]),
                    retained_bases=int(gc[name+'_bases'].iloc[i]) if name.endswith('_flank') else int(name[2:]),
                    binding=float(scores.binding_fraction.iloc[i]),maf=float(data.maf.iloc[i])))
            pip_col,status_col=(('finemap_pip','finemap_pip_status') if event.method=='FINEMAP' else ('gctb_PIP','gctb_pip_status'))
            pip=a[pip_col].to_numpy(float)
            status=a[status_col].to_numpy()
            qc=status=='observed_qc_passed'
            unknown=status=='not_assessed_or_unmatched'
            assert qc[i] and pip[i]>=.1 and np.isnan(pip[unknown]).all()
            spans=regions.loc[regions.locus_id.eq(old.loc[event.target,'locus_id']),['chrom','start','end']]
            tc=cres.loc[cres.chrom.eq(data.chrom.iloc[i]) & cres.start.le(data.pos0.iloc[i]) & cres.end.gt(data.pos0.iloc[i])]
            spans=pd.concat([spans,tc[['chrom','start','end']]])
            outside=np.ones(len(data),bool)
            for span in spans.itertuples(): outside &= ~(data.chrom.eq(span.chrom)&data.pos0.ge(span.start)&data.pos0.lt(span.end)).to_numpy()
            fixed=(scores.selected_motif_id.eq(scores.selected_motif_id.iloc[i]).to_numpy()
                   & (substitution==substitution[i]) & (np.abs(data.maf.to_numpy()-data.maf.iloc[i])<=.02+1e-12)
                   & (np.abs(scores.binding_fraction.to_numpy()-scores.binding_fraction.iloc[i])<=.1+1e-12))
            for threshold in ['0.1','0.2']:
                ld=data['ld_'+threshold].to_numpy()
                for domain in ['DNase','FOODIE']:
                    domain_mask=scores.joint_DNase.to_numpy().copy()
                    if domain=='FOODIE':domain_mask &= scores.joint_FOODIE.to_numpy()
                    for exclusion in ['cross_chromosome','distinct_ld_and_locus']:
                        base=domain_mask & outside & (ld!=ld[i])
                        if exclusion=='cross_chromosome':base &= data.chrom.ne(data.chrom.iloc[i]).to_numpy()
                        for name in GC_NAMES:
                            prefix=dict(program=program,method=event.method,target=event.target,rsid=event.rsid,
                                ld_threshold=threshold,domain=domain,exclusion=exclusion,gc_definition=name)
                            features=np.column_stack([data.maf,gc[name],scores.binding_fraction])
                            valid=np.isfinite(features).all(axis=1)
                            mask=base & fixed & valid & (np.abs(gc[name].to_numpy()-gc[name].iloc[i])<=GC_LIMIT+1e-12)
                            coverage.append(dict(**prefix,eligible_context_snps=int((base&valid).sum()),
                                unavailable_context_snps=int((base&~valid).sum()),
                                all_matching_snps=int(mask.sum()),all_matching_ld=len(set(ld[mask])),
                                unknown_matching_snps=int((mask&unknown).sum()),unknown_matching_ld=len(set(ld[mask&unknown]))))
                            for pool,pool_mask in [('qc_observed',qc),('qc_low_pip_le001',qc&(pip<=.01))]:
                                pp=dict(**prefix,pool=pool)
                                eligible=base & valid & pool_mask
                                ids=np.flatnonzero(mask & pool_mask)
                                chosen=select_controls(ids,features,i,ld)
                                record=dict(**pp,controls=len(ids),control_ld=len(set(ld[ids])),
                                    control_chromosomes=data.chrom.iloc[ids].nunique(),selected_ld=len(chosen),
                                    max_abs_smd=np.nan,original_gc51_smd=np.nan,original_gc51_max_difference=np.nan,
                                    max_chromosome_weight=np.nan)
                                if len(chosen):
                                    bal=smd(features[[i]],features[chosen],features[eligible])
                                    original=gc.gc51.to_numpy()[:,None]
                                    record.update(max_abs_smd=float(bal.max()),
                                        original_gc51_smd=float(smd(original[[i]],original[chosen],original[eligible])[0]),
                                        original_gc51_max_difference=float(np.abs(original[chosen]-original[i]).max()),
                                        max_chromosome_weight=float(data.chrom.iloc[chosen].value_counts().max()/len(chosen)))
                                    for col,value in zip(['maf','gc','binding'],bal):record['smd_'+col]=float(value)
                                record['background_screen_pass']=bool(record['control_ld']>=5 and record['max_abs_smd']<=.2)
                                summaries.append(record)
                                for j in chosen:
                                    selections.append(dict(**pp,control=data.variant_key.iloc[j],control_ld=ld[j],
                                        control_chrom=data.chrom.iloc[j],weight=1/len(chosen),pip=pip[j],status=status[j],
                                        gc_difference=float(abs(gc[name].iloc[j]-gc[name].iloc[i])),
                                        gc51_difference=float(abs(gc.gc51.iloc[j]-gc.gc51.iloc[i])),
                                        maf_difference=float(abs(data.maf.iloc[j]-data.maf.iloc[i])),
                                        binding_difference=float(abs(scores.binding_fraction.iloc[j]-scores.binding_fraction.iloc[i]))))
                                if name=='gc51':
                                    prev=previous.loc[previous.program.eq(program)&previous.method.eq(event.method)
                                        &previous.target.eq(event.target)&previous.ld_threshold.eq(threshold)&previous.domain.eq(domain)
                                        &previous.exclusion.eq(exclusion)&previous.pool.eq(pool)]
                                    assert len(prev)==1 and int(prev.iloc[0].control_ld)==record['control_ld'] and int(prev.iloc[0].controls)==len(ids)
                                    reproduction.append(dict(**pp,reproduced=True))
                                if exclusion=='cross_chromosome':
                                    for held in sorted(set(data.chrom)-{data.chrom.iloc[i]}):
                                        remain=data.chrom.ne(held).to_numpy()
                                        subset=ids[remain[ids]]
                                        held_chosen=select_controls(subset,features,i,ld)
                                        bal=smd(features[[i]],features[held_chosen],features[eligible&remain]) if len(held_chosen) else np.full(3,np.nan)
                                        leaveouts.append(dict(**pp,held_out_control_chromosome=held,
                                            control_ld=len(set(ld[subset])),selected_ld=len(held_chosen),max_abs_smd=float(bal.max()),
                                            screen_pass=bool(len(set(ld[subset]))>=5 and float(bal.max())<=.2)))
        print('DONE',program,flush=True)
    result=pd.DataFrame(summaries)
    assert len(result)==384 and len(reproduction)==64
    for name,rows in [('gc_matching_summary.tsv',summaries),('selected_controls.tsv.gz',selections),
        ('leave_one_control_chromosome.tsv.gz',leaveouts),('context_and_measurement_coverage.tsv',coverage),
        ('target_gc_definitions.tsv',target_rows),('gc_binding_correlations.tsv',correlations),
        ('previous_gc51_reproduction.tsv',reproduction)]:save(pd.DataFrame(rows),out/name)
    assert all(sha(p)==value for p,value in inputs.items())
    assert FASTA.stat().st_size==fasta_stat['size'] and FASTA.stat().st_mtime_ns==fasta_stat['mtime_ns']
    write_json(out/'summary.json',dict(inputs=inputs,script_sha256=sha(__file__),reference=fasta_stat,
        variants=len(data),comparison_rows=len(result),baseline_rows_reproduced=64,
        original_results_unchanged=True,gc_fraction_caliper=GC_LIMIT,binding_caliper=.1,maf_caliper=.02,
        interpretation='Alternative GC-definition sensitivity only. No adopted replacement, formal P/FDR, or independent causal validation.',
        leaveout='Leave-one-control-chromosome robustness, not a trained-model validation or independent replication.'))
    write_json(out/'COMPLETE.json',dict(outputs={p.name:sha(p) for p in out.iterdir() if p.is_file()}))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    main(p.parse_args().out)
