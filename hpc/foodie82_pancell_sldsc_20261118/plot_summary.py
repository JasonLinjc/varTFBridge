"""Plot complete-panel enrichment with a common scale and explicit QC."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch
import numpy as np
import pandas as pd


def main(root):
    out=root/'summary_v1'
    receipt=json.loads((out/'summary.json').read_text())
    assert receipt['observed']==3444 and receipt['paired_results']==1722
    data=pd.read_csv(root/'collection/sldsc_results.tsv',sep='\t',keep_default_na=False)
    panel_order=['blood29','biochemical28','other25_regenie']
    trait_order=[t for panel in panel_order for t in sorted(data.loc[data.panel.eq(panel),'trait'].unique())]
    cells=['K562','GM12878','HepG2']+sorted(set(data.cell)-{'K562','GM12878','HepG2'})
    matrices=[];qvalues=[];qc=[]
    for annotation in ['FPraw','NDRraw']:
        d=data[data.annotation.eq(annotation)]
        matrices.append(d.pivot(index='trait',columns='cell',values='Enrichment').loc[trait_order,cells].apply(pd.to_numeric,errors='coerce').to_numpy())
        qvalues.append(d.pivot(index='trait',columns='cell',values='enrichment_q_global_3444').loc[trait_order,cells].apply(pd.to_numeric,errors='coerce').to_numpy())
        qc.append(d.pivot(index='trait',columns='cell',values='qc_flags').loc[trait_order,cells].ne('').to_numpy())
    values=np.concatenate([m[~q] for m,q in zip(matrices,qc)])
    lim=max(1.,float(np.percentile(np.abs(values-1),97.5)))
    norm=TwoSlopeNorm(vmin=1-lim,vcenter=1,vmax=1+lim)
    cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad('#d0d0d0')
    pdf=PdfPages(out/'foodie82_21cells_FPraw_NDRraw.pdf')
    fig,axes=plt.subplots(1,2,figsize=(19,23),sharey=True)
    fig.subplots_adjust(left=.29,right=.91,bottom=.08,top=.94,wspace=.13)
    for ax,m,q,bad,title in zip(axes,matrices,qvalues,qc,['FOODIE footprint (FPraw)','NDR (NDRraw)']):
        image=ax.imshow(np.ma.masked_where(bad,m),aspect='auto',interpolation='none',cmap=cmap,norm=norm)
        for i,j in zip(*np.where((q<=.05)&(m>1)&(~bad))):ax.text(j,i,'*',ha='center',va='center',fontsize=6,color='black')
        ax.set_xticks(range(len(cells)));ax.set_xticklabels(cells,rotation=65,ha='right',fontsize=8)
        ax.set_yticks(range(len(trait_order)));ax.set_yticklabels(trait_order,fontsize=7)
        ax.set_title(title,fontsize=13)
        for y in [28.5,56.5]:ax.axhline(y,color='#333333',linewidth=1)
    cax=fig.add_axes([.93,.28,.012,.43]);fig.colorbar(image,cax=cax,extend='both').set_label('Heritability enrichment (shared scale)')
    fig.suptitle('82 traits across 21 FOODIE cell backgrounds',fontsize=18,y=.975)
    fig.text(.29,.025,'* Positive enrichment with global BH q <= 0.05 (3,444 tests). Gray: retained QC flags.\n'
             'Panels: 29 blood traits / 28 biochemical traits / 25 other traits. Colors clipped at pooled 97.5th percentile distance from 1.\n'
             'Separate baselineLD + annotation fits; cell rankings and FP/NDR point estimates do not test differences between them.',fontsize=9)
    fig.savefig(out/'foodie82_enrichment_heatmap.png',dpi=150)
    pdf.savefig(fig);plt.close(fig)
    cs=pd.read_csv(out/'cell_summary.tsv',sep='\t').pivot(index='cell',columns='annotation',values='global_significant_positive_traits').loc[cells]
    fig,ax=plt.subplots(figsize=(13,5.5));x=np.arange(len(cells))
    ax.bar(x-.2,cs['FPraw'],width=.4,label='FOODIE footprint',color='#a6384f')
    ax.bar(x+.2,cs['NDRraw'],width=.4,label='NDR',color='#3d799d')
    ax.set_xticks(x);ax.set_xticklabels(cells,rotation=55,ha='right',fontsize=9)
    ax.set_ylabel('Traits with positive enrichment\n(global BH q <= 0.05; QC unflagged)')
    ax.set_ylim(0,max(1,float(cs.to_numpy().max())+2));ax.legend(frameon=False)
    ax.set_title('Descriptive counts among the same 82 traits')
    fig.tight_layout();fig.savefig(out/'foodie82_significant_trait_counts.png',dpi=160)
    pdf.savefig(fig);plt.close(fig);pdf.close()
    (out/'plot_provenance.json').write_text(json.dumps(dict(shared_center=1,shared_half_range=lim,
        clipping='97.5th percentile absolute distance from 1, pooled across unflagged FPraw and NDRraw estimates',
        stars='QC-unflagged positive enrichment with global BH q<=0.05',
        comparison='descriptive; no between-annotation or between-cell statistical test'),indent=2)+'\n')


if __name__=='__main__':main(Path(sys.argv[1]))
