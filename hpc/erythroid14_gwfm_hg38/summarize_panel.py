#!/usr/bin/env python3
"""Summarize completed GWFM outputs without modifying fits or exports."""
import argparse
import csv
import json
import math
import statistics
from pathlib import Path


def table(path):
    with path.open() as handle:
        header = next(handle).split()
        return [dict(zip(header, line.split())) for line in handle if line.strip()]


def summarize(root):
    results = []
    for trait in ['HC','HP','RBC','MCH','MCHC','MCV','RBCDW','MSCV','MRV','IRF','RC','RP','HLDRC','HLSRP']:
        d = root/'traits'/trait
        prefix = d/'results'/f'{trait}_hg38'
        par = table(Path(str(prefix)+'.parRes'))
        cs = table(Path(str(prefix)+'.lcs'))
        cs_summary = {a.strip(): float(b.strip()) for line in Path(str(prefix)+'.lcsRes').read_text().splitlines()
                      for a,b in [line.rsplit(':',1)]}
        if trait == 'MCH':
            qc = json.loads((d/'qc/paired_comparison.json').read_text())
            high = [dict(PIP=x['hg38_pip'], GelmanRubin_R=x['hg38_rhat'])
                    for x in table(d/'qc/paired_high_pip_comparison.tsv') if float(x['hg38_pip']) >= .9]
            counts = dict(pip_ge_0_9=qc['hg38_high_pip'])
            skeptical = qc['hg38_skeptical_snps']
        else:
            qc = json.loads((d/'qc/postfit.json').read_text())
            high = table(Path(str(prefix)+'.high_pip.tsv'))
            counts = qc['counts']
            skeptical = qc['skeptical_snps']
        if len(high) != counts['pip_ge_0_9']:
            raise ValueError(f'{trait}: high PIP count differs between QC and exported table')
        one = sum(int(x['Size']) == 1 for x in cs)
        if one != int(cs_summary['Number of 1-SNP credible sets']) or len(cs)-one != int(cs_summary['Number of multi-SNP credible sets']):
            raise ValueError('Credible-set summary mismatch')
        global_flags = [x['Parameter']+'='+x['GelmanRubin_R'] for x in par
                        if not math.isfinite(float(x['GelmanRubin_R'])) or float(x['GelmanRubin_R']) > 1.2]
        r = dict(trait=trait, pip_ge_09=len(high), pip_ge_099=sum(float(x['PIP']) >= .99 for x in high),
            cs_total=len(cs), cs_singleton=one, cs_multi=len(cs)-one,
            cs_median_size=statistics.median(int(x['Size']) for x in cs) if cs else None,
            cs_mean_size=cs_summary['Average credible set size'],
            cs_with_unconverged_snps=sum(int(x['NumUnconvgSNPs']) > 0 for x in cs),
            high_pip_rhat_gt12=sum(float(x['GelmanRubin_R']) > 1.2 for x in high),
            high_pip_rhat_nonfinite=sum(not math.isfinite(float(x['GelmanRubin_R'])) for x in high),
            high_pip_rhat_gt11=sum(float(x['GelmanRubin_R']) > 1.1 for x in high),
            all_variant_rhat_gt12=counts.get('rhat_gt_1_2'),
            all_variant_rhat_nonfinite=counts.get('rhat_nonfinite'),
            skeptical_snps=skeptical,
            global_rhat_flags=';'.join(global_flags) or 'none',
            nonfinite_parameter_sd=';'.join(x['Parameter'] for x in par if not math.isfinite(float(x['SD']))) or 'none',
            hsq=float(next(x['Mean'] for x in par if x['Parameter']=='hsq')),
            hsq_rhat=float(next(x['GelmanRubin_R'] for x in par if x['Parameter']=='hsq')),
            cs_pip_threshold=cs_summary['PIP threshold'], cs_pep_threshold=cs_summary['PEP threshold'])
        results.append(r)
    return results


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    a = p.parse_args()
    print(json.dumps(summarize(a.root), indent=2, allow_nan=False))
