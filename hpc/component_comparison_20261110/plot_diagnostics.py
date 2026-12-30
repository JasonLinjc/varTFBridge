"""Render collected small summaries, leaving bulk evidence on HPC."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'reports/component_comparison_20261110'
S=OUT/'summary'
b=pd.read_csv(S/'balance_and_AI_missingness.tsv',sep='\t')
r=pd.read_csv(S/'matching_readiness.tsv',sep='\t')
features=['log_MAF','GC_501','log_DNase','log_TSS','log_association']
labels=['LD-reference MAF (log10)','GC, 501 bp','DNase signal (log1p)',
        'Nearest coding TSS (log10)','GWAS strength (log1p)']
fig,(ax,ret)=plt.subplots(1,2,figsize=(11,4.5),gridspec_kw={'width_ratios':[2,1]})
for name,label,color in [('FP_vs_nonFP_all_DNase_SNV','Before matching','#7d8597'),
                         ('all_DNase_SNV_matched','All DNase SNVs, matched','#2563eb'),
                         ('common_cached_AI_matched','Cached AI subset, matched','#d97706')]:
    q=b[b.comparison.eq(name)].set_index('feature').reindex(features)
    ax.plot(q.SMD.abs(),range(len(features)),marker='o',label=label,color=color)
ax.axvline(.1,color='#dc2626',linestyle='--',linewidth=1)
ax.set_yticks(range(len(features)),labels);ax.invert_yaxis()
ax.set_xlabel('Absolute standardized mean difference')
ax.set_title('Balance diagnostics (not a causal test)');ax.legend(fontsize=8)
for i,row in enumerate(r.itertuples()):
    ret.bar(i,row.total_FP,color='#e2e8f0',width=.6)
    ret.bar(i,row.retained_FP,color=['#2563eb','#d97706'][i],width=.6)
    ret.text(i,row.total_FP+2,f'{row.retained_FP}/{row.total_FP}',ha='center')
ret.set_xticks(range(len(r)),['All DNase\nSNVs','Cached AI\nsubset']);ret.set_ylabel('FOODIE SNPs')
ret.set_ylim(0,max(r.total_FP)*1.2);ret.set_title('Retained with 3 controls')
fig.tight_layout()
fig.savefig(OUT/'matching_diagnostics.png',dpi=170)
fig.savefig(OUT/'matching_diagnostics.pdf')
