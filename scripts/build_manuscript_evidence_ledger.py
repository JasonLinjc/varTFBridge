#!/usr/bin/env python3
"""Build a bounded, source-located literature ledger without upgrading evidence."""
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'reports/manuscript_evidence_audit_20261102'
HPC = '/__vartfbridge__/work/varTFBridge/manuscript_evidence_audit_20261102'
HK = 'https://haematologica.org/article/view/5341'
HK24 = 'https://onlinelibrary.wiley.com/doi/full/10.1111/bjh.19368'
CT = 'https://link.springer.com/article/10.1186/s13059-019-1728-x'
CTSUP = 'https://media.springernature.com/original/springer-static/esm/art%3A10.1186%2Fs13059-019-1728-x/MediaObjects/13059_2019_1728_MOESM2_ESM.pdf'
RUNX = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC8395016/'
TK = 'https://pubmed.ncbi.nlm.nih.gov/9374541/'
TL = 'https://www.csbj.org/article/S2001037024001582/pdf'


def main():
    candidates = {r['rsid']: r for r in csv.DictReader((OUT / 'six_case_candidate_summary.tsv').open(), delimiter='\t')}
    ledger = []

    def add(rs, edge, status, observation, source, locator, cell, caveat):
        ledger.append(dict(rsid=rs, variant_key_hg38=candidates[rs]['variant_key'],
            edge=edge, literature_status=status, observation=observation,
            source_url=source, source_locator=locator, experimental_context=cell,
            limitation=caveat, checked_on='2026-11-02',
            project_gene_candidates=candidates[rs]['scope_candidate_genes'],
            project_usable_tf_hypotheses=candidates[rs]['scope_usable_TF_components'],
            project_chain_source='six_case_candidate_summary.tsv; HPC source tables',
            manuscript_role='published_reference' if rs in ['rs187500777', 'rs57565032'] else
                            'published_computational_context' if rs == 'rs73900579' else 'unvalidated_candidate'))

    add('rs187500777', 'identity', 'verified', 'rs187500777 corresponds to erythroid HK1 c.-193A>G.', HK24,
        'Genetic testing and data analysis; Table 1', 'patient genetics', '2009 numbering relative to translation start, not TSS.')
    add('rs187500777', 'variant_to_TF_binding', 'direct_in_vitro', 'Mutant probe loses specific complexes; c-Jun supershift identifies a component.', HK,
        'Figure 3A/B; EMSA methods', 'K562 nuclear extract', 'Not an endogenous allele-specific ChIP experiment.')
    add('rs187500777', 'TF_to_CRE_occupancy', 'direct_region_occupancy', 'c-Jun ChIP-PCR supports endogenous promoter occupancy.', HK,
        'Figure 4; 227 bp amplicon', 'K562', 'Regional occupancy does not itself measure the mutant allele effect.')
    add('rs187500777', 'variant_to_CRE_activity', 'direct_single_variant_reporter', '562 bp promoter: -193G activity 8% of WT; -373C alone unchanged; double mutant no additional reduction.', HK,
        'Promoter constructs; Figure 2', 'K562; four experiments with duplicates', 'Episomal reporter; not a precise endogenous edit.')
    add('rs187500777', 'CRE_to_gene', 'promoter_assigned', 'Construct tests erythroid HK1 promoter.', HK,
        'Figure 2', 'K562', 'Other project rE2G genes are not validated by this construct.')
    add('rs187500777', 'gene_to_trait', 'clinical_combined_genotype', 'HK deficiency and mild hemolysis occurred with a second coding/splicing allele.', HK,
        'Figure 1; Table 1; Discussion', 'family', 'Does not isolate the promoter SNP effect on the current population RBC trait.')
    add('rs187500777', 'framework_recovery', 'partial', 'JUN/AP-1 hypotheses and HK1 are present in the fixed K562 network.', '',
        'six_case_candidate_summary.tsv', 'project K562', 'Current FINEMAP/GCTB disagree; MAFK perturbation cannot validate c-Jun.')

    add('rs57565032', 'identity', 'verified', 'G/T SNP; published plot uses hg19 region chr12:132300000-132575000.', CT,
        'Results: disease-associated SNP examples', 'lymphoblastoid lines', 'Project uses hg38 12:131949846:G>T; do not mix assemblies.')
    add('rs57565032', 'variant_to_motif', 'sequence_score', 'CTCF motif score decreases from 8 to 6.', CTSUP,
        'Figure S16B; PDF page 17', 'motif model', 'A score is not a binding assay.')
    add('rs57565032', 'variant_to_TF_binding', 'genotype_associated_occupancy', 'Ten lymphoblastoid ChIP tracks show genotype-associated CTCF signal differences.', CTSUP,
        'Figure S16A; pages 17-18', '10 lymphoblastoid lines', 'No SNP editing or controlled isogenic comparison.')
    add('rs57565032', 'CRE_to_gene', 'genotype_associated_expression', 'S16C plots ULK1, with p<0.001 between 0|0 and 0|1.', CTSUP,
        'Figure S16C and caption; pages 17-18', 'genotyped RNA-seq samples', 'Not EP400; 1|1 does not justify a monotonic allele-dose claim; sample counts not shown in panel.')
    add('rs57565032', 'gene_to_trait', 'not_established', 'Paper cites RDW GWAS association.', CT,
        'Results: disease-associated SNP examples', 'GWAS plus lymphoblastoid evidence', 'ULK1 mediation of RDW is not experimentally established.')
    add('rs57565032', 'framework_recovery', 'TF_and_gene_mismatch', 'Frozen K562 chains contain EP400 and CTCFL/other TFs; CTCF and ULK1 are not recovered there.', '',
        'six_case_candidate_summary.tsv', 'project K562 versus literature lymphoblastoid', 'Use as a partial/context-dependent comparison, not full-chain validation.')

    add('rs73900579', 'identity', 'verified', 'T>C SNP assigned to RUNX1 regulatory element R1RE18.', RUNX,
        'Section 3.4', 'informatics', 'Specific TF identity is not established.')
    add('rs73900579', 'variant_to_TF_binding', 'computational_only', 'Regulatory motif changes discussed.', RUNX,
        'Sections 3.4/3.6', 'sequence annotation', 'No same-SNP NFATC3 binding validation established in this paper.')
    add('rs73900579', 'variant_to_CRE_activity', 'not_established', 'R1RE21 reporter-related examples concern different SNPs.', RUNX,
        'Section 3.4: rs2249650 and rs2268276', 'different regulatory element', 'Do not transfer those results to R1RE18/rs73900579.')
    add('rs73900579', 'CRE_to_gene', 'regulatory_landscape_hypothesis', 'R1RE18 is discussed within RUNX1 regulatory landscape.', RUNX,
        'Sections 3.4/3.6', 'informatics', 'No isolated SNP-to-RUNX1 expression mechanism established.')
    add('rs73900579', 'gene_to_trait', 'GWAS_association', 'RDW association cited; functional consequence prediction reported.', RUNX,
        'Sections 3.4/3.6', 'GWAS/sequence predictions', 'Prediction terminology is not clinical pathogenicity or trait mediation proof.')
    add('rs73900579', 'framework_recovery', 'partial_gene_context', 'RUNX1 appears in project network; NFATC3 versus NFATC2 remains unresolved.', '',
        'six_case_candidate_summary.tsv', 'project K562', 'AI accessibility and reporter endpoints disagree.')

    for rs in ['rs4332427', 'rs10133795', 'rs144204502']:
        for edge in ['variant_to_TF_binding', 'variant_to_CRE_activity', 'CRE_to_gene', 'gene_to_trait']:
            add(rs, edge, 'no_direct_variant_validation_verified_in_bounded_search',
                'Project evidence supports a hypothesis; no same-SNP experiment verified for this edge.', '',
                'literature_search_log.json; prior bounded literature review', 'not established',
                'Not evidence that no study exists; no first-discovery claim; project ChIP is not allele-specific.')
    add('rs144204502', 'TF_gene_background', 'gene_level_context_not_SNP',
        'Human fibroblast footprinting identified an E2F-like TK promoter site at -97 to -89 from major TSS.', TK,
        'Abstract', 'human fibroblasts', 'No rs144204502 allele comparison or mapping of that old motif coordinate to this SNP.')
    add('rs144204502', 'other_trait_association', 'statistical_colocalization',
        'Telomere length/COVID susceptibility shared signal; PP.H4=0.66.', TL,
        'Figure 2C; Supplementary Table 4', 'GWAS statistics', 'Not E2F-TK1 binding validation or erythroid trait mediation.')
    with (OUT / 'literature_edge_ledger.tsv').open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(ledger[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(ledger)
    searches = dict(date='2026-11-02', queries=[
        '"rs4332427"', '"rs10133795"',
        '"rs4332427" (luciferase OR CRISPR OR functional)',
        '"rs10133795" (luciferase OR CRISPR OR functional)',
        '"rs144204502" (E2F OR TK1 OR functional)',
        '"rs187500777" "193" 2024',
        '"Transcriptional Regulation of RUNX1: An Informatics Analysis" rs73900579',
        '"9374541" "E2F" "97"'],
        primary_sources=[HK, HK24, CT, CTSUP, RUNX, TK, TL],
        limitation='Bounded exact-rsID/source-led review; not exhaustive full-text, allele-alias or supplement search; no absence/novelty proof.',
        key_correction='Sadowski Figure S16C is ULK1 expression, not EP400; not an isogenic edit.',
        supplement_pdf_hpc=HPC + '/literature/sadowski_2019_supplement.pdf',
        supplement_sha256='b736ae3532bcaa6979d69dad0983fb10f309db106b924d210d88796bac579e24',
        inspected_pdf_pages=[17, 18], ledger_rows=len(ledger))
    (OUT / 'literature_search_log.json').write_text(json.dumps(searches, ensure_ascii=False, indent=2) + '\n')
    assert len({(r['rsid'], r['edge']) for r in ledger}) == len(ledger)
    print(json.dumps({'ledger_rows': len(ledger), 'variants': len(candidates)}))


if __name__ == '__main__':
    main()
