"""Uniform K562 footprint-member evidence audit; preserve frozen genetic QC."""
import argparse
import bisect
import gzip
import hashlib
import json
import re
import shutil
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta

B = Path('/__vartfbridge__/work/varTFBridge')
PREV = B / 'cs_member_review_20261104'
PROJECTION = B / 'foodie_erythroid14_projection_20261022'
SCOPE = B / 'k562_noncoding_scope_audit_20261102/attempt2'
FP = B / 'foodie_three_cell_20261020/input/K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz'
GTF = Path('/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.annotation.gtf')
PFM = Path('/__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt')
FASTA = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')
MODELS = ['chrombpnet', 'cherimoya', 'legnet', 'malinois']


def read(p):
    return pd.read_csv(p, sep='\t', keep_default_na=False)


def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda: f.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def save(p, value):
    p.write_text(json.dumps(value, indent=2, ensure_ascii=False) + '\n')


def write(p, records):
    pd.DataFrame(records).to_csv(p, sep='\t', index=False)


def joined(values):
    return ';'.join(sorted({str(x) for x in values if str(x)}))


def prepare(root):
    for name in ['workflow', 'metadata', 'inputs', 'outputs', 'evidence', 'small']:
        (root / name).mkdir(exist_ok=False)
    sets = read(PREV / 'sets_with_anchor_groups.tsv.gz')
    assert len(sets) == 7851 and sets.all_member_qc.all()
    members = pd.concat([read(p) for p in sorted(PREV.glob('traits/*/members.tsv.gz'))])
    members = members.merge(sets[['trait', 'locus', 'k', 'cs', 'n_fp', 'LD_group']],
                            on=['trait', 'locus', 'k', 'cs'], validate='many_to_one')
    members = members[members.fp.ne('')].copy()
    assert members.qc.all()
    members.to_csv(root / 'evidence/original_member_genetics.tsv.gz', sep='\t', index=False)
    variants = members[['key', 'rsid']].drop_duplicates('key').rename(columns={'key': 'variant_key'})
    assert len(variants) == 210 and variants.variant_key.is_unique
    prior = read(SCOPE / 'all_K562_variant_scope.tsv')
    variants['previously_audited'] = variants.variant_key.isin(prior.variant_key)
    assert variants.previously_audited.sum() == 94
    fa = Fasta(str(FASTA), as_raw=True, sequence_always_upper=True)
    sequences, rows = [], []
    for r in variants.itertuples():
        chrom, pos, change = r.variant_key.split(':')
        pos = int(pos); ref, alt = change.split('>'); start = pos - 1
        match = str(fa['chr' + chrom][start:start + len(ref)]) == ref
        status = 'ready' if match and len(ref) == len(alt) == 1 else 'unsupported_non_SNV' if match else 'reference_mismatch'
        seq = str(fa['chr' + chrom][start-1057:start+1057])
        if status == 'ready' and (len(seq) != 2114 or set(seq) - set('ACGT')):
            status = 'sequence_context_QC_failed'
        rows.append(dict(variant_key=r.variant_key, rsid=r.rsid,
                         previously_audited=r.previously_audited, reference_match=match,
                         is_SNV=len(ref) == len(alt) == 1, AI_input_status=status))
        if status != 'ready':
            continue
        def pair(length, shift):
            offset = length // 2 + shift
            fragment = seq[1057-offset:1057-offset+length]
            assert fragment[offset] == ref and len(fragment) == length
            edited = fragment[:offset] + alt + fragment[offset+1:]
            return dict(ref=fragment, alt=edited, offset=offset,
                        ref_sha256=hashlib.sha256(fragment.encode()).hexdigest(),
                        alt_sha256=hashlib.sha256(edited.encode()).hexdigest())
        sequences.append(dict(candidate_key=r.variant_key, edit_id=r.variant_key+'__edit1',
                              match_key=r.variant_key, gwfm_ids=r.rsid, interpretation='resolved',
                              ref=ref, alt=alt, long=pair(2114, 0),
                              short={str(s): pair(200, s) for s in [0, -20, 20]}))
    fa.close()
    write(root / 'inputs/variants.tsv', rows)
    with gzip.open(root / 'inputs/sequences.json.gz', 'wt') as f:
        json.dump(sequences, f)
    for name in ['score.py', 'run.sh', 'run_model.sh']:
        shutil.copy2(PREV / 'workflow' / name, root / 'workflow' / name)
    shutil.copy2(PREV / 'metadata/scorer.sha256', root / 'metadata/scorer.sha256')
    (root / 'models').symlink_to(PREV / 'models', target_is_directory=True)
    sources = [PREV/'sets_with_anchor_groups.tsv.gz', SCOPE/'all_K562_variant_scope.tsv', FP]
    save(root / 'metadata/preparation.json', dict(variants=len(rows), previously_audited=94,
         newly_audited=116, scorable=len(sequences), original_QC_preserved=True,
         input_sha256=sha(root/'inputs/sequences.json.gz'),
         source_sha256={str(p): sha(p) for p in sources},
         scope='Multi-member modal-k credible sets only; not the entire candidate universe.'))
    print('PREPARED', len(rows), 'SCORABLE', len(sequences), flush=True)


def audit(root):
    universe = read(root / 'inputs/variants.tsv')
    variants = {}; bychrom = defaultdict(list)
    for r in universe.itertuples():
        chrom, pos, change = r.variant_key.split(':'); ref, alt = change.split('>')
        v = dict(variant_key=r.variant_key, rsid=r.rsid, chrom='chr'+chrom,
                 start0=int(pos)-1, end0=int(pos)-1+len(ref), ref=ref, alt=alt,
                 reference_match=r.reference_match, is_SNV=r.is_SNV,
                 features=[], splice=[], raw_FP_ids=[])
        variants[r.variant_key] = v; bychrom[v['chrom']].append((v['start0'], r.variant_key))
    for c in bychrom:
        bychrom[c].sort()
    starts = {c: [x[0] for x in vv] for c, vv in bychrom.items()}
    maxref = max(len(v['ref']) for v in variants.values())
    def overlapping(c, s, e, pad=0):
        a = bychrom.get(c, []); ps = starts.get(c, [])
        for _, key in a[bisect.bisect_left(ps, s-maxref-pad):bisect.bisect_left(ps, e+pad)]:
            v = variants[key]
            if v['start0'] < e+pad and s-pad < v['end0']:
                yield v
    fps = defaultdict(list)
    for f in read(FP).itertuples():
        for v in overlapping(f.Chrom, int(f.Start), int(f.End)):
            if int(f.Start) <= v['start0'] and v['end0'] <= int(f.End):
                v['raw_FP_ids'].append(f.footprint_id)
                fps[v['variant_key']].append((int(f.Start), int(f.End), f.footprint_id))
    assert all(v['raw_FP_ids'] for v in variants.values())
    # Inspect all annotated transcripts; an alternative coding transcript is not ignored.
    txbounds={};gtfhash=hashlib.sha256()
    with GTF.open('rb') as f:
        for raw in f:
            gtfhash.update(raw)
            if raw.startswith(b'#'):continue
            fields=raw.rstrip().split(b'\t',8)
            chrom=fields[0].decode()
            if chrom not in bychrom:continue
            feature=fields[2].decode()
            if feature not in ['transcript','exon','CDS','UTR','start_codon','stop_codon']:continue
            s,e=int(fields[3])-1,int(fields[4]);attr=dict(re.findall(r'(\w+) "([^"]*)"',fields[8].decode()))
            tx=attr.get('transcript_id','')
            if feature=='transcript':txbounds[tx]=(s,e);continue
            near=list(overlapping(chrom,s,e,8 if feature=='exon' else 0))
            if not near:continue
            rec=dict(feature=feature,start0=s,end0=e,strand=fields[6].decode(),gene=attr.get('gene_name',attr.get('gene_id','')),
                     gene_type=attr.get('gene_type',''),transcript=tx,tags=re.findall(r'tag "([^"]*)"',fields[8].decode()))
            for v in near:
                if v['start0']<e and s<v['end0']:v['features'].append(rec)
                if feature=='exon':
                    bounds=txbounds.get(tx)
                    if bounds is None:
                        v['splice'].append(dict(status='transcript_boundary_unresolved',**rec));continue
                    for edge,inner in [(s, s!=bounds[0]),(e,e!=bounds[1])]:
                        if not inner:continue
                        if edge==s:canonical=(s-2,s);region=(s-8,s+3)
                        else:canonical=(e,e+2);region=(e-3,e+8)
                        if v['start0']<region[1] and region[0]<v['end0']:
                            v['splice'].append(dict(status='canonical_splice_dinucleotide' if v['start0']<canonical[1] and canonical[0]<v['end0'] else 'splice_region_window',edge0=edge,**rec))
    save(root / 'evidence/consequences.json', list(variants.values()))
    chip = json.loads((SCOPE / 'chip_coverage.json').read_text())
    peaks = defaultdict(set); hits = []
    for m in chip['tested_files']:
        p = Path(m['path'])
        assert hashlib.md5(p.read_bytes()).hexdigest() == m['md5']
        with gzip.open(p, 'rt') as f:
            for line in f:
                c, s, e, *_ = line.split(); s = int(s); e = int(e)
                for v in overlapping(c, s, e):
                    if s <= v['start0'] and v['end0'] <= e:
                        key = v['variant_key']; peaks[key].add(m['tf'])
                        hits.append(dict(variant_key=key, TF=m['tf'], file=m['file'], start0=s, end0=e))
    write(root / 'evidence/chip_hits.tsv.gz', hits)
    save(root / 'metadata/chip_coverage.json', chip)
    ident = read(B / 'foodie_three_cell_projection_20261021/results_v2/identity/motif_identity.tsv')
    ident = ident[ident.identity_status.eq('resolved')].set_index('motif_id').to_dict('index')
    exp = read(PROJECTION / 'results/scaffold/K562.gene_expression.tsv.gz')
    expr = {r.gene_id: min(float(r.rep1), float(r.rep2)) for r in exp.itertuples()}
    sys.path.insert(0, str(PROJECTION / 'code'))
    from run_motif_perturbation_pilot import load_pwms, score_batch
    pwms = load_pwms(PFM, ident)
    seqs = json.loads(gzip.open(root/'inputs/sequences.json.gz', 'rt').read())
    motifs = []; qualified = defaultdict(list)
    for motif, pwm in pwms.items():
        mat = score_batch([s['long']['ref'][993:1122] for s in seqs], [s['alt'] for s in seqs], pwm)
        for seq, score in zip(seqs, mat):
            fraction = max(score[:2]) / pwm.max(axis=1).sum()
            if abs(score[3]) < .1 or fraction < .5:
                continue
            key = seq['match_key']; v = variants[key]; meta = ident[motif]
            left = v['start0'] + score[4] - (len(pwm)-1)/2
            assert abs(left-round(left)) < 1e-6
            start = round(left); end = start+len(pwm)
            assert start <= v['start0'] < end
            inside = [fp for s, e, fp in fps[key] if s <= start and end <= e]
            expressed = all(expr.get(g, -1) >= 1 for g in meta['human_ensembl_ids'].split(';'))
            matched = all(t in peaks[key] for t in meta['human_tf_symbols'].split('::'))
            row = dict(variant_key=key, rsid=v['rsid'], motif_id=motif, TF=meta['human_tf_symbols'],
                       ref_score=score[0], alt_score=score[1], modulation=score[3], binding_fraction=fraction,
                       expressed_both=expressed, start0=start, end0=end, complete_in_fp=bool(inside),
                       footprint_ids=joined(inside), all_component_peaks=matched)
            motifs.append(row)
            if inside and expressed:
                qualified[key].append(row)
    write(root/'evidence/motif_hits.tsv.gz', motifs)
    links = defaultdict(list)
    for x in read(B/'foodie_three_cell_20261020/resources_v2/input/ENCFF976OKL.bed.gz').to_dict('records'):
        for v in overlapping(x['#chr'], int(x['start']), int(x['end'])):
            if int(x['start']) <= v['start0'] and v['end0'] <= int(x['end']):
                links[v['variant_key']].append(dict(variant_key=v['variant_key'], element=x['name'],
                    start0=x['start'], end0=x['end'], gene=x['TargetGene'], gene_id=x['TargetGeneEnsemblID'],
                    score=x['Score'], expressed_both=expr.get(str(x['TargetGeneEnsemblID']).split('.')[0], -1) >= 1))
    write(root/'evidence/re2g_links.tsv.gz', [x for group in links.values() for x in group])
    rows = []; chains = []
    for key, v in variants.items():
        coding = any(f['feature'] in ['CDS', 'start_codon', 'stop_codon'] for f in v['features'])
        splice = joined(f['status'] for f in v['splice'])
        state = ('pending_reference' if not v['reference_match'] else 'pending_non_SNV' if not v['is_SNV'] else
                 'excluded_coding' if coding else 'pending_splice' if splice else
                 'in_scope' if qualified[key] else 'pending_TF_hypothesis')
        rows.append(dict(variant_key=key, rsid=v['rsid'], scope_state=state, coding_overlap=coding,
                         UTR_overlap=any(f['feature']=='UTR' for f in v['features']), splice_flags=splice,
                         noncoding_exon_overlap=any(f['feature']=='exon' and f['gene_type']!='protein_coding' for f in v['features']),
                         raw_FP_ids=joined(v['raw_FP_ids']), usable_TFs=joined(x['TF'] for x in qualified[key]),
                         matched_chip_TFs=joined(x['TF'] for x in qualified[key] if x['all_component_peaks']),
                         expressed_target_genes=joined(x['gene'] for x in links[key] if x['expressed_both']),
                         other_target_genes=joined(x['gene'] for x in links[key] if not x['expressed_both'])))
        for m in qualified[key]:
            for g in links[key]:
                chains.append(dict(**m, **{k: val for k, val in g.items() if k not in ['variant_key', 'start0', 'end0', 'expressed_both']},
                                   target_expressed_both=g['expressed_both'], CRE_start0=g['start0'], CRE_end0=g['end0'], scope_state=state))
    write(root/'evidence/uniform_scope.tsv', rows)
    write(root/'evidence/TF_FP_gene_chains.tsv.gz', chains)
    save(root/'metadata/audit.json', dict(variants=len(rows), motifs_tested=len(pwms), chip_files=len(chip['tested_files']),
         scope_counts=pd.DataFrame(rows).scope_state.value_counts().to_dict(), gtf_sha256=gtfhash.hexdigest(),
         motif_thresholds=dict(abs_modulation_min=.1, binding_fraction_min=.5, TF_TPM_both_min=1),
         motif_geometry='SNP-spanning optimum must be entirely within direct footprint',
         ChIP='Selected collection only; overlapping peaks do not establish allelic effects or unique TF identity',
         gene_links='DNase-only rE2G; all competing genes retained'))
    print('AUDITED', pd.DataFrame(rows).scope_state.value_counts().to_dict(), flush=True)


def collect(root):
    sys.path.insert(0, str(B/'dnase4_same_ai_20261026/workflow'))
    from collect_dnase4_ai import summarize_contexts, direction_set
    prep = json.loads((root/'metadata/preparation.json').read_text())
    for p, expected in prep['source_sha256'].items():
        assert sha(p) == expected
    n = prep['scorable']; frames = []
    frozen = json.loads((B/'foodie702_four_models_20260924/metadata/summary.json').read_text())['models']
    for model in MODELS:
        assert (root/'outputs'/f'{model}.success').is_file()
        meta = json.loads((root/'metadata'/f'{model}.json').read_text())
        p = root/'outputs'/f'{model}.tsv.gz'
        assert meta['status'] == 'complete' and meta['edits'] == n
        assert meta['input_sha256'] == prep['input_sha256'] == sha(root/'inputs/sequences.json.gz')
        assert meta['output_sha256'] == sha(p)
        assert all(x['identical_allele_zero_effect'] and x['batch_consistency'] for x in meta['validation'])
        orig = {x['assay']: x for x in frozen[model]['provenance']}
        for x in meta['provenance']:
            for field in ['model_sha256', 'input_length', 'config_sha256']:
                if field in x:
                    assert x[field] == orig[x['assay']][field]
        f = read(p)
        assert f.status.eq('ok').all() and np.isfinite(f[['effect','ref_prediction','alt_prediction']].to_numpy()).all()
        assert not f.duplicated(['edit_id','assay','orientation','shift']).any()
        for _, g in f.groupby(['edit_id','assay']):
            shifts = [0] if model in MODELS[:2] else [-20,0,20]
            assert set(zip(g.orientation,g['shift'])) == {(o,s) for o in ['forward','reverse'] for s in shifts}
        frames.append(f)
    contexts = pd.concat(frames); primary = summarize_contexts(contexts)
    assert len(primary) == n*6 and len(contexts) == n*20
    old = read(PREV/'small/four_member_AI.tsv')
    sentinel = primary.merge(old, on=['match_key','model','assay'], suffixes=('_new','_old'), validate='one_to_one')
    assert len(sentinel) >= 6
    for col in ['effect','ref_prediction','alt_prediction','reverse_effect']:
        np.testing.assert_allclose(sentinel[col+'_new'], sentinel[col+'_old'], rtol=1e-4, atol=1e-5)
    primary.to_csv(root/'outputs/primary_scores.tsv.gz', sep='\t', index=False)
    rows = []
    for key, g in primary.groupby('match_key'):
        robust = g[g.legacy_robust]
        families = {m:direction_set(x, True) for m,x in g.groupby('model')}
        supported = {m:s for m,s in families.items() if s != 'no_robust_direction'}
        signs = set(supported.values())
        status = ('direction_conflict' if 'conflict' in signs or {'gain','loss'} <= signs else
                  'multifamily_direction_concordant' if len(supported)>=2 else
                  'single_family_direction_support' if supported else 'scored_without_robust_direction')
        rows.append(dict(variant_key=key, ai_status=status, robust_gain=int(robust.direction.eq('gain').sum()),
                         robust_loss=int(robust.direction.eq('loss').sum()), all_context_stable=int(g.all_context_sign_stable.sum()),
                         family_directions=';'.join(f'{m}:{s}' for m,s in families.items())))
    out = read(root/'inputs/variants.tsv').merge(read(root/'evidence/uniform_scope.tsv'),
          on=['variant_key','rsid'], validate='one_to_one').merge(pd.DataFrame(rows),on='variant_key',how='left',validate='one_to_one')
    out['ai_status'] = out.ai_status.fillna('not_scored')
    out['supported_chain'] = out.scope_state.eq('in_scope') & out.expressed_target_genes.ne('') & out.ai_status.eq('multifamily_direction_concordant')
    out['supported_chain_with_chip'] = out.supported_chain & out.matched_chip_TFs.ne('')
    out.to_csv(root/'small/all_210_evidence.tsv',sep='\t',index=False)
    members = read(root/'evidence/original_member_genetics.tsv.gz')
    overlay = members.merge(out, left_on='key',right_on='variant_key',suffixes=('_original',''),validate='many_to_one')
    overlay.to_csv(root/'evidence/trait_member_overlay.tsv.gz',sep='\t',index=False)
    assert len(out)==210 and len(overlay)==len(members)
    cols = ['trait','locus','k','cs','LD_group']
    summary = overlay.groupby(cols).agg(n_fp=('key','nunique'),n_supported=('supported_chain','sum'),n_with_chip=('supported_chain_with_chip','sum')).reset_index()
    summary.to_csv(root/'small/updated_FP_sets.tsv',sep='\t',index=False)
    save(root/'small/COMPLETE.json', dict(variants=len(out),scored=n,primary_rows=len(primary),context_rows=len(contexts),
         scope_counts=out.scope_state.value_counts().to_dict(), AI_counts=out.ai_status.value_counts().to_dict(),
         supported_chain_variants=int(out.supported_chain.sum()), supported_with_chip_variants=int(out.supported_chain_with_chip.sum()),
         sentinel_scores_checked=len(sentinel), all_source_hashes_unchanged=True,
         caveats=['Multi-member modal-k CS subset only; excludes singleton cases and saturated regions',
                  'Member QC is not independent-search stability validation',
                  'AI sign agreement is not an effect-size significance test',
                  'FINEMAP marginal PIP stays separate from conditional CS probability and GCTB PIP',
                  'No new experimental or allele-specific TF-binding validation']))
    print((root/'small/COMPLETE.json').read_text(),flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage', choices=['prepare','audit','collect'])
    p.add_argument('--root', type=Path, required=True)
    args = p.parse_args()
    globals()[args.stage](args.root)
