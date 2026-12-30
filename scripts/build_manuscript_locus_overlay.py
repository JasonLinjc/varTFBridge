"""Create versioned HPC master tables and bounded three-locus evidence extracts."""
import csv
import gzip
import json
from itertools import zip_longest
from pathlib import Path

PROJECT = Path('/__vartfbridge__/work/varTFBridge')
MASTER = PROJECT / 'manuscript_evidence_audit_20261102/tables'
OUT = PROJECT / 'manuscript_locus_review_20261104'
MAC = PROJECT / 'rs144204502_mac_sensitivity_20261103'
KEY = '17:78187152:C>T'
LOCUS = 'MCVclump_chr17_77356380_78782255'
TARGETS = {'rs144204502', 'rs4332427', 'rs10133795'}


def read_gz(path):
    with gzip.open(path, 'rt') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def main():
    OUT.mkdir(exist_ok=True)
    bounded = OUT / 'bounded'
    bounded.mkdir(exist_ok=True)
    summary = json.loads((MAC / 'collection/summary.json').read_text())
    assert summary['completed'] == 12 and summary['original_scientific_files_sha256_preserved']
    fields = dict(mac_review_trait='MCV', mac_review_locus=LOCUS,
                  mac_review_status='stable_under_tested_MAC_and_kmax_sensitivities',
                  mac_review_source=str(MAC/'collection/summary.json'))
    for b in summary['branches']:
        assert b['completed'] == 6 and all(len(x['target_sets'])==3 for x in b['runs'])
        assert all(s['members']==['rs144204502'] for x in b['runs'] for s in x['target_sets'])
        tag = b['branch']
        for k in ['target_pip_min','target_pip_max','max_regional_pip_range','max_posterior_at_cap']:
            fields[tag+'_'+k] = b[k]
        fields[tag+'_target_cs'] = 'singleton_in_reported_k5_k6_k7_models'
    stats = {}
    for name,trait_table in [('candidate_trait_evidence_with_audit',True),('candidate_cell_master',False)]:
        src = MASTER/(name+'.tsv.gz')
        dst = OUT/(name+'_mac_review.tsv.gz')
        with gzip.open(src,'rt') as inp, gzip.open(dst,'xt') as out:
            reader=csv.DictReader(inp,delimiter='\t')
            assert not set(reader.fieldnames).intersection(fields)
            writer=csv.DictWriter(out,fieldnames=reader.fieldnames+list(fields),delimiter='\t',lineterminator='\n')
            writer.writeheader()
            count=updated=0
            for row in reader:
                count+=1
                match=row['variant_key']==KEY and row['rsid']=='rs144204502'
                if trait_table:
                    match=match and row['trait']=='MCV' and row['locus_id']==LOCUS
                if match:
                    row.update(fields)
                    updated+=1
                writer.writerow(row)
        assert updated>0
        for old,new in zip_longest(read_gz(src),read_gz(dst)):
            assert old and new and all(new[k]==v for k,v in old.items())
        stats[name]=dict(rows=count,updated_rows=updated,source=str(src),output=str(dst))
    projector=PROJECT/'foodie_erythroid14_projection_20261022/results/chains/all_candidate_chains.tsv.gz'
    perturb=PROJECT/'foodie_ota_perturbseq_20261025/gene_pair_support/candidate_TF_component_target_support.tsv.gz'
    chains=[r for r in read_gz(projector) if r['cell']=='K562' and r['rsid'] in TARGETS]
    pairs={}
    for r in read_gz(perturb):
        if r['cell']=='K562':
            pairs.setdefault((r['human_program_id'],r['target_gene_id']),[]).append(r)
    outrows=[]
    for c in chains:
        for p in pairs.get((c['human_program_id'],c['target_gene_id']),[{}]):
            cols='rsid variant_key footprint_id fp_start fp_end element_id element_start element_end chain_id human_tf_symbols selected_motif_id origin primary_ordinary_priority target_gene_symbol re2g_score re2g_accession target_tpm_rep1 target_tpm_rep2'.split()
            entry={k:c[k] for k in cols}
            entry.update({k:p.get(k,'') for k in 'tf_component source_symbol gene_pair_measured knockdown_target_log2fc knockdown_target_p q_K562_candidate_pairs assay_status'.split()})
            outrows.append(entry)
    assert {r['rsid'] for r in outrows}==TARGETS
    with (bounded/'chain_pair_extract.tsv').open('x') as out:
        w=csv.DictWriter(out,fieldnames=outrows[0],delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(outrows)
    (bounded/'master_receipt.json').write_text(json.dumps(dict(tables=stats,projection=str(projector),perturbation=str(perturb),rows=len(outrows),original_fields_verified=True),indent=2)+'\n')
    print(stats)


if __name__=='__main__':
    main()
