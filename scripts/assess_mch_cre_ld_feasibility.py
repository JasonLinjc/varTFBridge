#!/usr/bin/env python3
"""Feasibility only: CRE/LD-unit network backgrounds and separate motif controls."""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta

BASE = Path('/__vartfbridge__/work/varTFBridge')
NETWORK = BASE / 'foodie_eregulon_calibration_20261021/base'
OLD = BASE / 'foodie_mch_allqc_ld_calibration_20261025'
FASTA = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')
GTF = Path('/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.annotation.gtf')
METHODS = ('FINEMAP', 'GCTB')
PILOT = ('TAL1::GATA1', 'KLF10', 'ZKSCAN5', 'ZNF142')


def sha(path):
    path = Path(path)
    digest = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(2**20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path, value):
    with path.open('x') as f:
        json.dump(value, f, indent=2, allow_nan=False)
        f.write('\n')


def read(path, **kwargs):
    return pd.read_csv(path, sep='\t', keep_default_na=False, na_values=[''], **kwargs)


def verify(folder, key='outputs'):
    receipt = json.loads((folder / 'COMPLETE.json').read_text())
    for name, value in receipt[key].items():
        assert sha(folder / name) == value, str(folder / name)
    return receipt


def save(frame, path):
    frame.to_csv(path, sep='\t', index=False, na_rep='')


def smd(target, control, pool):
    sd = np.std(pool, axis=0)
    delta = np.abs(np.mean(target, axis=0) - np.mean(control, axis=0))
    return np.divide(delta, sd, out=np.where(delta < 1e-12, 0., np.inf), where=sd > 0)


def variants_in_intervals(intervals, data):
    result = {}
    for chrom, group in intervals.groupby('chrom'):
        subset = data.loc[data.hg38_chrom.eq(str(chrom).removeprefix('chr'))]
        subset = subset.sort_values('hg38_pos')
        positions = subset.hg38_pos.to_numpy() - 1
        ids = subset.index.to_numpy()
        for row in group.itertuples():
            left, right = np.searchsorted(positions, [row.start, row.end])
            result[row.unit_id] = set(ids[left:right])
    return result


def coding_mask(data):
    """Any-transcript CDS/start/stop overlap; not a complete consequence annotation."""
    spans = defaultdict(list)
    with GTF.open() as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            fields = line.split('\t', 8)
            if fields[2] in ('CDS', 'start_codon', 'stop_codon'):
                spans[fields[0]].append((int(fields[3])-1, int(fields[4])))
    mask = np.zeros(len(data), dtype=bool)
    for chrom, group in data.groupby('hg38_chrom'):
        intervals = sorted(spans.get('chr'+chrom, []))
        if not intervals:
            continue
        starts = np.array([x[0] for x in intervals])
        max_ends = np.maximum.accumulate([x[1] for x in intervals])
        pos = group.hg38_pos.to_numpy()-1
        index = np.searchsorted(starts, pos, side='right')-1
        mask[group.index] = (index>=0)&(max_ends[np.maximum(index,0)]>pos)
    return mask


def build_cre_inventory(data, edges, out):
    edges = edges.copy()
    edges['cre'] = (edges.chrom + ':' + edges.element_start.astype(str)
                    + '-' + edges.element_end.astype(str))
    fasta = Fasta(str(FASTA), as_raw=True, sequence_always_upper=True)
    rows, genes, variants = [], {}, {}
    for cre, group in edges.groupby('cre', sort=True):
        first = group.iloc[0]
        start, end = int(first.element_start), int(first.element_end)
        seq = fasta[str(first.chrom)][start:end]
        canonical = sum(seq.count(base) for base in 'ACGT')
        gene = group.drop_duplicates('target_gene_id')
        # Preserve source rE2G anchors; this is not a new annotated-TSS inference.
        anchor = pd.to_numeric(group.target_tss, errors='raise')
        rows.append(dict(unit_id=cre, chrom=first.chrom, start=start, end=end,
            length=end-start, gc=(seq.count('G')+seq.count('C'))/canonical if canonical else np.nan,
            canonical_fraction=canonical/(end-start), n_genes=gene.target_gene_id.nunique(),
            n_fp=group.footprint_id.nunique(), footprint_ids=';'.join(sorted(set(group.footprint_id))),
            promoter=bool(anchor.between(start-2000, end+2000).any()),
            re2g_max=float(group.re2g_score.max()),
            gene_logexpr=float(np.log2(gene.target_expression_tpm.astype(float)+1).median()), n_cre=1))
        genes[cre] = set(gene.target_gene_id)
    fasta.close()
    inventory = pd.DataFrame(rows)
    variants = variants_in_intervals(inventory, data)
    inventory['union_accessible_snvs'] = inventory.unit_id.map(lambda key: len(variants[key]))
    save(inventory, out / 'cre_inventory.tsv.gz')
    memberships = {key: set(g.cre) for key, g in edges.groupby('human_program_id')}
    return inventory, variants, genes, memberships


def method_units(inventory, variants, genes, data, method, threshold, kind):
    qc = data[method + '_qc_eligible']
    ldcol = 'locus_unit_r2_' + threshold
    rows, weights, sets = [], {}, {}
    ambiguous = 0
    for row in inventory.itertuples():
        all_ids = variants[row.unit_id]
        known = sorted(i for i in all_ids if qc.loc[i])
        lds = set(data.loc[list(all_ids), ldcol])
        if not known or row.canonical_fraction < 1 or len(lds) != 1:
            ambiguous += int(bool(known) and len(lds) > 1)
            continue
        record = row._asdict()
        record.pop('Index')
        record.update(ld=next(iter(lds)), n_snps=len(known),
            maf=float(data.loc[known, 'maf'].mean()), coverage=len(known)/len(all_ids))
        rows.append(record)
        sets[row.unit_id] = set(known)
    table = pd.DataFrame(rows)
    if kind == 'LD':
        grouped, ldsets = [], {}
        membership = read(OLD / 'prepared/unit_membership.tsv')
        for ld, group in table.groupby('ld'):
            subset = set().union(*(sets[key] for key in group.unit_id))
            union = set().union(*(variants[key] for key in group.unit_id))
            gene = set().union(*(genes[key] for key in group.unit_id))
            # Region spans come from validated unit membership, not CRE extent.
            span = membership.loc[membership.unit_id.eq(ld)].iloc[0]
            grouped.append(dict(unit_id=ld, ld=ld, chrom=group.chrom.iloc[0],
                start=int(span.unit_start), end=int(span.unit_end),
                length=int(span.unit_end-span.unit_start), gc=float(group.gc.mean()),
                n_genes=len(gene), n_fp=len(set(';'.join(group.footprint_ids).split(';'))),
                promoter=bool(group.promoter.any()),
                re2g_max=float(group.re2g_max.max()), gene_logexpr=float(group.gene_logexpr.median()),
                n_cre=len(group), n_snps=len(subset), maf=float(data.loc[list(subset), 'maf'].mean()),
                coverage=len(subset)/len(union)))
            ldsets[ld] = subset
        table, sets = pd.DataFrame(grouped), ldsets
    for key, subset in sets.items():
        weights[key] = float(data.loc[list(subset), method + '_eligible_pip'].sum())
    return table.reset_index(drop=True), sets, weights, ambiguous


def candidate_matrix(table, kind, setting):
    ratios = ['length', 'n_snps', 'n_genes', 'n_fp'] + (['n_cre'] if kind == 'LD' else [])
    features = np.column_stack([np.log2(table[c]) for c in ratios] +
        [table.gc, table.maf, table.coverage] +
        ([table.re2g_max, table.gene_logexpr] if setting == 'link_context' else []))
    limits = np.array([1.] * len(ratios) + [.05, .05, .20] +
                      ([.20, 1.] if setting == 'link_context' else []))
    matches = []
    for i in range(len(table)):
        mask = (np.abs(features-features[i]) <= limits+1e-12).all(axis=1)
        mask &= table.promoter.to_numpy() == table.promoter.iloc[i]
        matches.append(np.flatnonzero(mask))
    return matches, features, limits, ratios + ['gc', 'maf', 'coverage'] + (
        ['re2g_max', 'gene_logexpr'] if setting == 'link_context' else [])


def network_feasibility(data, inventory, variants, genes, memberships, modules, out):
    summaries, target_rows, selected_rows = [], [], []
    for method in METHODS:
        for threshold in ('0.1', '0.2'):
            cretable, cresets, _, ambiguous = method_units(inventory, variants, genes, data,
                                                         method, threshold, 'CRE')
            for kind in ('CRE', 'LD'):
                table, sets, _, _ = method_units(inventory, variants, genes, data, method, threshold, kind)
                save(table, out / f'{method}_r2{threshold}_{kind}_units.tsv.gz')
                for setting in ('structural', 'link_context'):
                    match, features, limits, feature_names = candidate_matrix(table, kind, setting)
                    for module in modules.itertuples():
                        crekeys = memberships.get(module.human_program_id, set())
                        tc = cretable.loc[cretable.unit_id.isin(crekeys)]
                        target_ld = set(tc.ld)
                        targets = np.flatnonzero(table.unit_id.isin(crekeys if kind == 'CRE' else target_ld))
                        module_ids = set().union(*(cresets[k] for k in tc.unit_id)) if len(tc) else set()
                        endpoint_ids = set().union(*(sets[table.unit_id.iloc[i]] for i in targets)) if len(targets) else set()
                        total_mass = float(data.loc[list(endpoint_ids), method+'_eligible_pip'].sum())
                        prefix = dict(program=module.human_tf_symbols, program_id=module.human_program_id,
                                      method=method, ld_threshold=threshold, unit=kind, matching=setting)
                        controls, counts, covered, unions = {}, {}, {}, set()
                        for i in targets:
                            candidate = np.array([j for j in match[i] if table.ld.iloc[j] not in target_ld], dtype=int)
                            controls[i] = candidate
                            groups = set(table.ld.iloc[candidate])
                            counts[i] = len(groups)
                            unions.update(groups)
                            target_rows.append(dict(**prefix, target=table.unit_id.iloc[i],
                                target_ld=table.ld.iloc[i], controls=len(candidate), control_ld=len(groups),
                                control_chromosomes=table.chrom.iloc[candidate].nunique()))
                        summary = dict(**prefix, target_units=len(targets), target_ld=len(target_ld),
                            measured_target_cres=len(tc), full_network_cres=len(crekeys),
                            endpoint_snvs=len(endpoint_ids), module_cre_snvs=len(module_ids),
                            endpoint_mass=total_mass, control_ld_union=len(unions),
                            multi_ld_cre_excluded=ambiguous)
                        for minimum in (1, 5, 10):
                            usable = [i for i in targets if counts[i] >= minimum]
                            selected_ids = set().union(*(sets[table.unit_id.iloc[i]] for i in usable)) if usable else set()
                            fraction = len(usable)/len(targets) if len(targets) else np.nan
                            mass = float(data.loc[list(selected_ids), method+'_eligible_pip'].sum())
                            summary[f'target_fraction_{minimum}ld'] = fraction
                            summary[f'mass_fraction_{minimum}ld'] = mass/total_mass if total_mass > 0 else np.nan
                        # At most one target and one control per LD group: diagnostic only.
                        pairs, used_targets, used_controls = [], set(), set()
                        for i in sorted(targets, key=lambda x: (len(controls[x]), table.unit_id.iloc[x])):
                            if table.ld.iloc[i] in used_targets:
                                continue
                            candidate = [j for j in controls[i] if table.ld.iloc[j] not in used_controls]
                            if not candidate:
                                continue
                            distance = np.sum(((features[candidate]-features[i])/limits)**2, axis=1)
                            j = candidate[int(np.argmin(distance))]
                            used_targets.add(table.ld.iloc[i]); used_controls.add(table.ld.iloc[j])
                            pairs.append((i, j))
                            selected_rows.append(dict(**prefix, target=table.unit_id.iloc[i],
                                control=table.unit_id.iloc[j], target_ld=table.ld.iloc[i], control_ld=table.ld.iloc[j]))
                        summary['allocated_pairs_distinct_ld'] = len(pairs)
                        if pairs:
                            a, b = np.array(pairs).T
                            balance = smd(features[a], features[b], features)
                            summary['max_abs_smd_allocated_subset'] = float(balance.max())
                            allocated_ids = set().union(*(sets[table.unit_id.iloc[i]] for i in a))
                            summary['allocated_mass_fraction'] = float(data.loc[list(allocated_ids), method+'_eligible_pip'].sum())/total_mass if total_mass > 0 else np.nan
                            for col, value in zip(feature_names, balance):
                                summary['smd_'+col] = float(value)
                        else:
                            summary['max_abs_smd_allocated_subset'] = np.nan
                            summary['allocated_mass_fraction'] = np.nan
                        contributions = data.loc[list(endpoint_ids)].groupby('locus_unit_r2_'+threshold)[method+'_eligible_pip'].sum()
                        summary['dominant_ld_mass_share'] = float(contributions.max()/total_mass) if total_mass > 0 else np.nan
                        summary['screen_pass'] = bool(len(target_ld)>=3 and
                            summary['target_fraction_5ld']>=.8 and summary['mass_fraction_5ld']>=.8 and
                            summary['max_abs_smd_allocated_subset']<=.2)
                        summaries.append(summary)
            print('NETWORK_DONE', method, threshold, flush=True)
    save(pd.DataFrame(summaries), out/'network_feasibility.tsv.gz')
    save(pd.DataFrame(target_rows), out/'network_target_control_counts.tsv.gz')
    save(pd.DataFrame(selected_rows), out/'network_allocated_pairs.tsv.gz')
    return pd.DataFrame(summaries)


def mutation(ref, alt):
    complement = str.maketrans('ACGT', 'TGCA')
    return min(ref+'>'+alt, ref.translate(complement)+'>'+alt.translate(complement))


def motif_feasibility(data, inventory, variants, memberships, modules, out):
    from run_motif_perturbation_pilot import Intervals
    from calibrate_motif_spatial_null import contains
    tracks = read(NETWORK/'program_tracks.tsv.gz')
    receipt = json.loads((NETWORK/'dnase_receipt.json').read_text())
    paths = [Path(x['path']) for x in receipt['files'] if x['cell']=='K562']
    for x in receipt['files']:
        if x['cell']=='K562': assert sha(Path(x['path'])) == x['sha256']
    dnase = Intervals(paths)
    snp_cres = defaultdict(set)
    for cre, ids in variants.items():
        for i in ids: snp_cres[i].add(cre)
    positions = data.hg38_pos.to_numpy()-1
    substitutions = np.array([mutation(r,a) for r,a in zip(data.ref, data.alt)])
    events, matches, selected = [], [], []
    for module in modules.loc[modules.human_tf_symbols.isin(PILOT)].itertuples():
        folder = OLD/'shards'/f'p{module.program_index:04d}'
        record = json.loads((folder/'COMPLETE.json').read_text())
        source = folder/record['attempt']/'program_scores.tsv.gz'
        assert sha(source) == record['outputs']['program_scores.tsv.gz']
        scores = read(source).set_index('variant_key').loc[data.variant_key].reset_index()
        assert scores.variant_key.tolist() == data.variant_key.tolist()
        center = positions+scores.center_offset.to_numpy()
        hit, center_accessible = np.zeros(len(data), bool), np.zeros(len(data), bool)
        t = tracks.loc[tracks.cell.eq('K562') & tracks.human_program_id.eq(module.human_program_id)]
        for chrom, group in data.groupby('hg38_chrom'):
            ix = group.index.to_numpy()
            intervals = t.loc[t.chrom.eq('chr'+chrom), ['start','end']].to_numpy()
            hit[ix] = contains(intervals, positions[ix]) & contains(intervals, center[ix])
            center_accessible[ix] = contains(dnase.data.get('chr'+chrom, np.empty((0,2))), center[ix])
        module_cre = memberships[module.human_program_id]
        in_cre = np.array([bool(snp_cres[i]) for i in data.index])
        in_module_cre = np.array([bool(snp_cres[i] & module_cre) for i in data.index])
        for method in METHODS:
            pip = data[method+'_eligible_pip']
            targets = np.flatnonzero(hit & in_module_cre & pip.ge(.1).to_numpy())
            for threshold in ('0.1','0.2'):
                ld = data['locus_unit_r2_'+threshold].to_numpy()
                target_lds = set(ld[targets])
                target_cres = set().union(*(snp_cres[i] for i in targets)) if len(targets) else set()
                for pool in ('qc_observed', 'qc_low_pip_le001'):
                    eligible = data[method+'_qc_eligible'].to_numpy() & in_cre & center_accessible
                    if pool=='qc_low_pip_le001': eligible &= pip.le(.01).to_numpy()
                    eligible &= ~np.isin(ld, list(target_lds))
                    eligible &= np.array([not bool(snp_cres[i] & target_cres) for i in data.index])
                    for i in targets:
                        m = eligible & scores.selected_motif_id.eq(scores.selected_motif_id.iloc[i]).to_numpy()
                        m &= substitutions==substitutions[i]
                        m &= np.abs(data.maf.to_numpy()-data.maf.iloc[i])<=.02+1e-12
                        m &= np.abs(data.gc51.to_numpy()-data.gc51.iloc[i])<=2/51+1e-12
                        m &= np.abs(scores.binding_fraction.to_numpy()-scores.binding_fraction.iloc[i])<=.1+1e-12
                        ids = np.flatnonzero(m)
                        prefix = dict(program=module.human_tf_symbols, method=method, ld_threshold=threshold,
                                      pool=pool, target=data.variant_key.iloc[i])
                        groups = set(ld[ids])
                        crecontrols = set().union(*(snp_cres[j] for j in ids)) if len(ids) else set()
                        event = dict(**prefix, target_pip=float(pip.iloc[i]), target_ld=ld[i],
                            target_modulation=float(scores.modulation.iloc[i]), controls=len(ids),
                            control_cre=len(crecontrols), control_ld=len(groups),
                            control_chromosomes=data.hg38_chrom.iloc[ids].nunique())
                        features = np.column_stack([data.maf, data.gc51, scores.binding_fraction])
                        scale = np.array([.02,2/51,.1])
                        distance = np.sum(((features[ids]-features[i])/scale)**2, axis=1)
                        choices = {}
                        for j in ids[np.argsort(distance, kind='stable')]:
                            choices.setdefault(ld[j], j)
                        chosen = list(choices.values())[:20]
                        event['selected_ld_groups'] = len(chosen)
                        event['max_single_snp_weight'] = 1/len(chosen) if chosen else np.nan
                        if chosen:
                            balance = smd(features[[i]], features[chosen], features[np.flatnonzero(eligible)])
                            event['max_abs_smd'] = float(balance.max())
                            event['max_control_chromosome_weight'] = float(data.hg38_chrom.iloc[chosen].value_counts().max()/len(chosen))
                            for j in chosen: selected.append(dict(**prefix, control=data.variant_key.iloc[j], control_ld=ld[j], weight=1/len(chosen)))
                        else: event['max_abs_smd'] = np.nan
                        event['screen_pass'] = bool(len(groups)>=5 and event['max_abs_smd']<=.2)
                        events.append(event)
                        for j in ids:
                            assert ld[j] not in target_lds and not snp_cres[j]&target_cres
                            matches.append(dict(**prefix, control=data.variant_key.iloc[j], control_ld=ld[j],
                                control_pip=float(pip.iloc[j]), control_modulation=float(scores.modulation.iloc[j])))
        print('MOTIF_DONE',module.human_tf_symbols,flush=True)
    save(pd.DataFrame(events),out/'motif_event_feasibility.tsv')
    save(pd.DataFrame(matches),out/'motif_all_matches.tsv.gz')
    save(pd.DataFrame(selected),out/'motif_ld_equal_selected.tsv.gz')
    return pd.DataFrame(events)


def main(args):
    args.out.mkdir(parents=True, exist_ok=False)
    verify(OLD/'prepared')
    paths = [OLD/'prepared/accessible_variants.tsv.gz', OLD/'prepared/unit_membership.tsv',
             NETWORK/'K562.base_edges.tsv.gz', NETWORK/'modules.tsv', NETWORK/'program_tracks.tsv.gz']
    initial = {str(p):sha(p) for p in paths}
    if args.exclude_coding:
        initial[str(GTF)] = sha(GTF)
    data = read(paths[0], dtype={'hg38_chrom':str})
    for method in METHODS:
        assert data[method+'_eligible_pip'].notna().equals(data[method+'_qc_eligible'])
    data = data.loc[data.K562_accessible & ~data.oversized].reset_index(drop=True)
    full_accessible_snvs = len(data)
    coding_excluded = 0
    if args.exclude_coding:
        mask = coding_mask(data)
        coding_excluded = int(mask.sum())
        save(data.loc[mask], args.out/'excluded_coding_snvs.tsv.gz')
        data = data.loc[~mask].reset_index(drop=True)
    assert data.variant_key.is_unique
    modules = read(NETWORK/'modules.tsv')
    modules = modules.loc[modules.cell.eq('K562') & modules.base_edges.gt(0)]
    assert len(modules)==282
    edges = read(NETWORK/'K562.base_edges.tsv.gz')
    inventory, variants, genes, memberships = build_cre_inventory(data, edges, args.out)
    network = network_feasibility(data, inventory, variants, genes, memberships, modules, args.out)
    motif = motif_feasibility(data, inventory, variants, memberships, modules, args.out)
    columns = ['method','ld_threshold','unit','matching']
    summary = network.groupby(columns).agg(modules=('program','size'),
        measured=('target_units',lambda x:int(x.gt(0).sum())),
        at_least3_target_ld=('target_ld',lambda x:int(x.ge(3).sum())),
        count_coverage80=('target_fraction_5ld',lambda x:int(x.ge(.8).sum())),
        mass_coverage80=('mass_fraction_5ld',lambda x:int(x.ge(.8).sum())),
        screen_pass=('screen_pass','sum')).reset_index()
    save(summary,args.out/'network_summary.tsv')
    save(network.loc[network.program.isin(PILOT)],args.out/'network_pilot_programs.tsv')
    save(network.loc[network.screen_pass],args.out/'network_screen_pass.tsv')
    motif_summary = motif.groupby(['program','method','ld_threshold','pool']).agg(
        events=('target','size'), control_ld_ge5=('control_ld',lambda x:int(x.ge(5).sum())),
        screen_pass=('screen_pass','sum')).reset_index()
    save(motif_summary,args.out/'motif_summary.tsv')
    assert all(sha(p)==value for p,value in initial.items())
    manifest = dict(inputs=initial, script_sha256=sha(Path(__file__)),
        fasta=dict(path=str(FASTA),size=FASTA.stat().st_size,mtime=FASTA.stat().st_mtime),
        old_inputs_unchanged=True,trait='MCH',cell='K562',ordinary_only=True,
        exclude_coding=args.exclude_coding, full_accessible_snvs=full_accessible_snvs,
        coding_excluded=coding_excluded,
        accessible_snvs=len(data),base_modules=len(modules),base_cres=len(inventory),
        cres_with_accessible_snvs=int(inventory.union_accessible_snvs.gt(0).sum()),
        network_rows=len(network),motif_event_rows=len(motif),
        claim='Feasibility only. No new P values, FDR, or biological independence claim.')
    write_json(args.out/'summary.json',manifest)
    write_json(args.out/'COMPLETE.json',dict(outputs={p.name:sha(p) for p in args.out.iterdir() if p.is_file()}))
    print(json.dumps(manifest,indent=2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--exclude-coding',action='store_true',help='Exclude any GENCODE v49 CDS/start/stop SNP.')
    main(parser.parse_args())
