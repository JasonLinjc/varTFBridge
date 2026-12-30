"""Audit rs10133795–MRV inputs and every supplied LD entry from native BED.

Genotypes are decoded only in RAM. No participant-level output, fitting,
filtering or LD regularization is performed. Summaries and aggregate LD stay HPC.
"""
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta

B = Path('/__vartfbridge__/work')
R = B/'varTFBridge/rs10133795_chain_comparison_20261106'
S = B/'erythroid14_regenie_clump_finemap_hg38_20260919/traits/MRV/loci/MRVclump_chr14_22762071_23853870'
RAW = B/'erythroid14_regenie_gwfm_hg38_20260915/source/MRV.site_all_site_all_var_result.2025-08-06.txt'
REF = Path('/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr14_GEL')
FASTA = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')
TARGET = 'rs10133795'


def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for data in iter(lambda: f.read(2**20), b''):
            h.update(data)
    return h.hexdigest()


def dump(p, value):
    p.write_text(json.dumps(value, indent=2, allow_nan=False,
        default=lambda x: x.item() if isinstance(x, np.generic) else str(x))+'\n')


def main():
    out = R/'ld_audit'; out.mkdir(exist_ok=False)
    paths = [S/'summary.tsv', S/'finemap/input.z', S/'ld.snplist', S/'ld.variant_qc.tsv',
             S/'n_samples.txt', S/'finemap/output.snp', S/'finemap/output.config',
             B/'varTFBridge/manuscript_evidence_audit_20261102/tables/stability_comparison.json']
    frozen = {str(p): sha(p) for p in paths}
    z = pd.read_csv(S/'finemap/input.z', sep=r'\s+').set_index('rsid', drop=False)
    s = pd.read_csv(S/'summary.tsv', sep='\t').set_index('rsid', drop=False)
    names = (S/'ld.snplist').read_text().splitlines()
    assert list(z.index) == list(s.index) == names and s.index.is_unique
    assert len(s) == 6271 and TARGET in s.index
    assert np.isfinite(z[['beta','se','maf']]).all().all() and z.se.gt(0).all()
    assert (z[['position','allele1','allele2']].to_numpy() == s[['position','allele1','allele2']].to_numpy()).all()
    np.testing.assert_allclose(z.beta, s.se*s.z, rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(z.se, s.se, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(z.maf, s.maf, rtol=0, atol=1e-12)
    lookup = {(int(x.position), *sorted([x.allele1,x.allele2])): x.rsid for x in s.itertuples()}
    assert len(lookup) == len(s)
    parts = []
    cols = ['CHROM','GENPOS','ID','ALLELE0','ALLELE1','A1FREQ','INFO','N','TEST','BETA','SE','MAC']
    rawstat = RAW.stat()
    for chunk in pd.read_csv(RAW, sep='\t', dtype=str, usecols=cols, chunksize=200000):
        f = chunk.loc[chunk.CHROM.eq('14') & chunk.TEST.eq('ADD')].copy()
        f = f.loc[pd.to_numeric(f.GENPOS).between(s.position.min(), s.position.max())]
        if f.empty:
            continue
        f['rsid'] = [lookup.get((int(p),*sorted([a.upper(),b.upper()])), '') for p,a,b in zip(f.GENPOS,f.ALLELE0,f.ALLELE1)]
        parts.append(f[f.rsid.ne('')])
    raw = pd.concat(parts).set_index('rsid', drop=False)
    assert raw.index.is_unique and set(raw.index) == set(s.index)
    raw = raw.loc[s.index]
    same = raw.ALLELE1.str.upper().to_numpy() == s.allele1.to_numpy()
    beta = np.where(same,raw.BETA.astype(float),-raw.BETA.astype(float))
    af = np.where(same,raw.A1FREQ.astype(float),1-raw.A1FREQ.astype(float))
    np.testing.assert_allclose(beta,s.beta,rtol=1e-10,atol=1e-12)
    np.testing.assert_allclose(af,s.effect_allele_frequency,rtol=0,atol=1e-12)
    np.testing.assert_allclose(raw.SE.astype(float),s.se,rtol=1e-10,atol=1e-12)
    np.testing.assert_array_equal(raw.N.astype(int),s.n)
    np.testing.assert_allclose(raw.INFO.astype(float),s['info'],rtol=0,atol=1e-12)
    frozen[str(RAW)] = sha(RAW)
    assert (RAW.stat().st_size,RAW.stat().st_mtime_ns) == (rawstat.st_size,rawstat.st_mtime_ns)
    print('RAW_GWAS_ALL_RETAINED_VARIANTS_VERIFIED',len(s),flush=True)
    offsets = {}
    refstats = {ext: dict(bytes=Path(str(REF)+ext).stat().st_size,mtime_ns=Path(str(REF)+ext).stat().st_mtime_ns) for ext in ['.bed','.bim','.fam']}
    for i,line in enumerate(Path(str(REF)+'.bim').open()):
        fields = line.split()
        if fields[1] in s.index:
            assert fields[1] not in offsets
            offsets[fields[1]] = (i,fields)
    assert set(offsets) == set(s.index)
    nref = sum(1 for _ in Path(str(REF)+'.fam').open()); assert nref == 24986
    width = (nref+3)//4
    matrix = np.empty((len(s),nref),dtype=np.float64)
    fa = Fasta(str(FASTA),as_raw=True,sequence_always_upper=True)
    freq = []; bedhash = hashlib.sha256()
    with Path(str(REF)+'.bed').open('rb') as handle:
        assert handle.read(3) == b'\x6c\x1b\x01'
        for k,(rs,row) in enumerate(s.iterrows()):
            j,a = offsets[rs]
            assert int(a[0]) == 14 and int(a[3]) == row.position and a[4:6] == [row.allele1,row.allele2]
            handle.seek(3+j*width); packed = handle.read(width); assert len(packed) == width
            bedhash.update(rs.encode()+b'\0'+packed)
            packed = np.frombuffer(packed,dtype=np.uint8)
            codes = ((packed[:,None]>>np.array([0,2,4,6],dtype=np.uint8))&3).ravel()[:nref]
            counts = np.bincount(codes,minlength=4); called = nref-int(counts[1]); ac = int(2*counts[0]+counts[2]); af1 = ac/(2*called)
            dosage = np.array([2.,np.nan,1.,0.])[codes]; dosage -= 2*af1; dosage[np.isnan(dosage)] = 0
            norm = np.linalg.norm(dosage); assert norm > 0
            matrix[k] = dosage/norm
            ref_matches = [a for a in [row.allele1,row.allele2] if str(fa['chr14'][int(row.position)-1:int(row.position)-1+len(a)]) == a]
            freq.append(dict(rsid=rs,position=int(row.position),A1=row.allele1,A2=row.allele2,
                native_A1_AF=af1,native_MAC=min(ac,2*called-ac),missing_rate=1-called/nref,
                GWAS_A1_AF=float(row.effect_allele_frequency),AF_difference=abs(af1-row.effect_allele_frequency),
                GWAS_beta=float(row.beta),GWAS_se=float(row.se),GWAS_z=float(row.z),GWAS_N=int(row.n),INFO=float(row['info']),
                hg38_reference_matching_alleles=';'.join(ref_matches),palindromic=set([row.allele1,row.allele2]) in [set('AT'),set('CG')]))
    fa.close()
    q = pd.DataFrame(freq).set_index('rsid',drop=False)
    cached = pd.read_csv(S/'ld.variant_qc.tsv',sep='\t').set_index('rsid').loc[s.index]
    np.testing.assert_allclose(q.native_A1_AF,cached.ld_a1_frequency,rtol=0,atol=1e-12)
    np.testing.assert_allclose(q.missing_rate,cached.missing_rate,rtol=0,atol=1e-12)
    q.to_csv(out/'variant_frequency_GWAS_audit.tsv.gz',sep='\t',index=False)
    assert q.loc[TARGET,'hg38_reference_matching_alleles'] == 'A'
    print('NATIVE_GENOTYPES_DECODED_IN_RAM',matrix.shape,flush=True)
    native = matrix@matrix.T
    del matrix
    stored = np.empty_like(native); ldhash = hashlib.sha256(); ldstat = (S/'ld.ld').stat()
    with (S/'ld.ld').open('rb') as handle:
        for i,line in enumerate(handle):
            ldhash.update(line); row = np.fromstring(line.decode(),sep=' ')
            assert len(row) == len(s) and np.isfinite(row).all()
            stored[i] = row
    assert i+1 == len(s)
    delta = float(abs(native-stored).max()); symmetry = float(abs(stored-stored.T).max())
    diagonal = float(abs(np.diag(stored)-1).max()); maxr = float(abs(stored).max())
    assert delta < 1e-8 and symmetry < 1e-8 and diagonal < 1e-8 and maxr <= 1+1e-8
    del native
    frozen[str(S/'ld.ld')] = ldhash.hexdigest()
    assert (ldstat.st_size,ldstat.st_mtime_ns) == ((S/'ld.ld').stat().st_size,(S/'ld.ld').stat().st_mtime_ns)
    target_index = s.index.get_loc(TARGET); target_row = stored[target_index]
    neighbours = q.copy(); neighbours['signed_r_to_target'] = target_row
    neighbours['r2_to_target'] = target_row**2
    neighbours['pair_z_residual_descriptive'] = (s.z.to_numpy()-target_row*s.loc[TARGET,'z'])/np.sqrt(np.maximum(1-target_row**2,1e-12))
    neighbours.loc[TARGET,'pair_z_residual_descriptive'] = np.nan
    neighbours.to_csv(out/'all_target_LD_GWAS_neighbours.tsv.gz',sep='\t',index=False)
    neighbours[(abs(target_row)>=.8)&(q.index!=TARGET)].to_csv(out/'target_high_LD_neighbours.tsv',sep='\t',index=False)
    # Check existing top configurations and conditional credible-set competitors.
    runroot = B/'varTFBridge/manuscript_evidence_audit_20261102/runs_v2/rs10133795'
    configurations = []; runfiles = [S/'finemap/output.config']+sorted(runroot.glob('*/output.config'))
    region_n = int((S/'n_samples.txt').read_text())
    for p in runfiles:
        frozen[str(p)] = sha(p)
        table = pd.read_csv(p,sep=r'\s+',nrows=10)
        for rank,c in table.iterrows():
            members = c['config'].split(','); idx = [s.index.get_loc(x) for x in members]
            sub = stored[np.ix_(idx,idx)]; zz = s.loc[members,'z'].to_numpy()
            eig,vec = np.linalg.eigh((sub+sub.T)/2)
            # Diagnostic ridge is not applied to any analysis input.
            conditioned = []
            for eps in [1e-8,1e-6,1e-4,1e-3]:
                inv = np.linalg.inv((1-eps)*sub+eps*np.eye(len(sub)))
                conditioned.append(dict(epsilon=eps,z_quadratic_over_N=float(zz@inv@zz/region_n),
                    max_abs_conditional_z=float(abs(inv@zz/np.sqrt(np.diag(inv))).max())))
            configurations.append(dict(source=str(p),rank=int(rank)+1,members=members,
                h2=float(c.h2),min_eigenvalue=float(eig[0]),condition_number=float(np.linalg.cond(sub)),
                near_null_z_energy=float(np.sum((vec[:,eig<1e-8].T@zz)**2)),diagnostic_ridge_only=conditioned))
    dump(out/'top_configuration_diagnostics.json',configurations)
    credible_members = ['rs10133795','rs2295124','rs8004215','rs8022680']
    ix = [s.index.get_loc(x) for x in credible_members]
    pd.DataFrame(stored[np.ix_(ix,ix)],index=credible_members,columns=credible_members).to_csv(out/'credible_members_signed_LD.tsv',sep='\t')
    q.loc[credible_members].to_csv(out/'credible_member_GWAS_reference.tsv',sep='\t',index=False)
    perfect = []
    for i in range(len(s)):
        for j in np.flatnonzero(abs(stored[i,i+1:]) > 1-1e-10)+i+1:
            perfect.append(dict(left=s.index[i],right=s.index[j],signed_r=float(stored[i,j]),
                orientation_aligned_z_difference=float(s.iloc[i].z-np.sign(stored[i,j])*s.iloc[j].z)))
    pd.DataFrame(perfect).to_csv(out/'perfect_LD_pairs.tsv.gz',sep='\t',index=False)
    # Deterministic sample spectrum: full comparison to a native Gram matrix is
    # performed above, but this is not a full dense eigendecomposition.
    rng = np.random.default_rng(20261106)
    sample = sorted(set(rng.choice(len(s),min(500,len(s)),replace=False))|set(ix))
    spectrum = np.linalg.eigvalsh(stored[np.ix_(sample,sample)])
    for p,h in frozen.items():
        if p != str(S/'ld.ld') and p != str(RAW):
            assert sha(p) == h,p
    for ext,st in refstats.items():
        now = Path(str(REF)+ext).stat(); assert st == dict(bytes=now.st_size,mtime_ns=now.st_mtime_ns)
    dump(out/'SOURCE_MANIFEST.json',dict(files_sha256=frozen,reference_files_stat=refstats,
         reference_BIM_sha256=sha(str(REF)+'.bim'),reference_FAM_sha256=sha(str(REF)+'.fam'),
         selected_BED_payload_sha256=bedhash.hexdigest(),BED_hash_scope='Ordered rsid plus decoded packed bytes for all 6271 selected variants; not full chromosome BED hash'))
    result = dict(target=TARGET,trait='MRV',variants=len(s),signed_LD_entries=len(s)**2,reference_n=nref,
        region_n_samples=region_n,variant_N_range=[int(s.n.min()),int(s.n.max())],
        raw_GWAS_all_retained_rows_verified=True,input_order_alleles_beta_SE_AF_N_INFO_verified=True,
        native_LD_all_pairs_max_difference=delta,full_symmetry_error=symmetry,full_diagonal_error=diagonal,
        full_max_absolute_r=maxr,all_reference_frequency_missingness_matches_cache=True,
        target_variant=q.loc[TARGET].to_dict(),reference_MAC_lt20=int(q.native_MAC.lt(20).sum()),
        frequency_difference_gt01=int(q.AF_difference.gt(.1).sum()),reference_base_unmatched=int(q.hg38_reference_matching_alleles.eq('').sum()),
        high_LD_target_neighbours=int(((abs(target_row)>=.8)&(q.index!=TARGET)).sum()),
        perfect_LD_pairs=len(perfect),sample_spectrum_N=len(sample),sample_min_eigenvalue=float(spectrum[0]),
        top_configurations_checked=len(configurations),negative_h2_top_configurations=sum(c['h2']<0 for c in configurations),
        target_neighbour_max_abs_descriptive_z_residual=float(neighbours.loc[(abs(target_row)>=.8)&(q.index!=TARGET),'pair_z_residual_descriptive'].abs().max()),
        representation_and_native_LD_audit_pass=True,
        LD_GWAS_statistical_model_assumptions='No calibrated whole-region model-fit clearance; residual screens are descriptive',
        palindromic_caveat='A/T near 50%: frequencies alone cannot resolve strand; hg38 REF, source labels, native A1 dosages and signed matrices were explicitly reconciled',
        scope='MRV retained region only; all native LD entries checked, sample spectrum only, existing GCTB global warning retained',
        original_QC_overwritten=False,new_fits=False,genotypes_persisted=False,job_id=os.environ.get('SLURM_JOB_ID'))
    dump(out/'SUMMARY.json',result)
    print(json.dumps(result,indent=2),flush=True)


if __name__ == '__main__':
    main()
