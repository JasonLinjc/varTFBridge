"""Plot FPraw, FP10, and NDRraw enrichment on the previous shared color scale."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


def main(root, out):
    source=root/'collection/three_annotation_results.tsv'
    receipt=json.loads((root/'collection/summary.json').read_text())
    assert receipt['validated_FP10']==1722 and receipt['missing']==0
    original_hash=hashlib.sha256(source.read_bytes()).hexdigest()
    data=pd.read_csv(source,sep='\t',keep_default_na=False)
    assert len(data)==5166 and not data.duplicated(['trait','cell','annotation']).any()
    assert set(data.annotation)=={'FPraw','FP10','NDRraw'}
    assert data.groupby('annotation').size().eq(1722).all()
    out.mkdir(exist_ok=False)
    order=['blood29','biochemical28','other25_regenie']
    traits=[t for panel in order for t in sorted(data.loc[data.panel.eq(panel),'trait'].unique())]
    cells=['K562','GM12878','HepG2']+sorted(set(data.cell)-{'K562','GM12878','HepG2'})
    matrices=[]
    assert len(traits)==82 and len(cells)==21
    for annotation in ['FPraw','FP10','NDRraw']:
        sub=data[data.annotation.eq(annotation)]
        def pivot(column):
            return sub.pivot(index='trait',columns='cell',values=column).loc[traits,cells]
        matrices.append((pivot('Enrichment').apply(pd.to_numeric,errors='coerce').to_numpy(),
                         pivot('Enrichment_p').apply(pd.to_numeric,errors='coerce').to_numpy(),
                         pivot('q_three_annotations_5166').apply(pd.to_numeric,errors='coerce').to_numpy(),
                         pivot('qc_flags').ne('').to_numpy()))
    old_plot=json.loads((root.parent/'foodie82_pancell_sldsc_20261118/summary_v1/plot_provenance.json').read_text())
    lim=old_plot['shared_half_range']
    norm=TwoSlopeNorm(vmin=1-lim,vcenter=1,vmax=1+lim)
    cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad('#d0d0d0')
    dot_face, dot_edge = 'white', '#222222'
    fig,axes=plt.subplots(1,3,figsize=(25.5,23),sharey=True)
    fig.subplots_adjust(left=.218,right=.927,bottom=.105,top=.94,wspace=.10)
    counts={}
    for ax,(effect,p,q,bad),annotation,title in zip(axes,matrices,['FPraw','FP10','NDRraw'],['FOODIE footprint (FPraw)','FOODIE footprint ±10 bp (FP10)','NDR (NDRraw)']):
        image=ax.imshow(np.ma.masked_where(bad,effect),aspect='auto',interpolation='none',cmap=cmap,norm=norm)
        nominal=(p<.05)&(~bad)&np.isfinite(effect)
        adjusted=(q<.05)&(~bad)&np.isfinite(effect)
        assert not np.any(adjusted&(~nominal))
        i,j=np.where(nominal&(~adjusted))
        ax.scatter(j,i,s=9,c=dot_face,edgecolors=dot_edge,linewidths=.3,zorder=3)
        i,j=np.where(adjusted)
        rgb=cmap(norm(effect[i,j]))[:,:3]
        linear=np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4)
        luminance=linear@np.array([.2126,.7152,.0722])
        dark=luminance<.40
        star_colors=np.where(dark,'white','black')
        star_edges=np.where(dark,'#222222','white')
        ax.scatter(j,i,s=46,c=star_colors,edgecolors=star_edges,linewidths=.25,marker='*',zorder=4)
        ax.set_xticks(range(len(cells)));ax.set_xticklabels(cells,rotation=65,ha='right',fontsize=8)
        ax.set_yticks(range(len(traits)));ax.set_yticklabels(traits,fontsize=7)
        ax.set_title(title,fontsize=13)
        for y in [28.5,56.5]:ax.axhline(y,color='#333333',linewidth=1)
        counts[annotation]=dict(nominal_P_lt_005=int(nominal.sum()),
                                 nominal_positive=int((nominal&(effect>1)).sum()),
                                 nominal_negative_estimate=int((nominal&(effect<0)).sum()),
                                 global_BH_q_lt_005=int(adjusted.sum()),
                                 global_BH_positive=int((adjusted&(effect>1)).sum()),
                                 global_BH_negative_estimate=int((adjusted&(effect<0)).sum()),
                                 dots_drawn=int((nominal&(~adjusted)).sum()),stars_drawn=int(adjusted.sum()),
                                 QC_masked=int(bad.sum()),white_stars=int(dark.sum()),black_stars=int((~dark).sum()))
    assert sum(x['stars_drawn'] for x in counts.values())==3
    assert [counts[a]['global_BH_positive'] for a in ['FPraw','FP10','NDRraw']]==[0,0,2]
    assert [counts[a]['nominal_positive'] for a in ['FPraw','FP10','NDRraw']]==[21,45,189]
    assert all(v['QC_masked']==21 for v in counts.values())
    cax=fig.add_axes([.944,.29,.009,.43])
    fig.colorbar(image,cax=cax,extend='both').set_label('Heritability enrichment (shared scale)')
    fig.suptitle('82 traits across 21 FOODIE cell backgrounds',fontsize=18,y=.975)
    legend=[Line2D([],[],marker='o',color='none',markerfacecolor=dot_face,markeredgecolor=dot_edge,
                   markersize=5,label='P < 0.05 (unadjusted); global BH q >= 0.05'),
            Line2D([],[],marker='*',color='none',markerfacecolor='black',markeredgecolor='white',
                   markersize=10,label='Global BH q < 0.05 (also P < 0.05; 5,166 tests)')]
    fig.legend(handles=legend,loc='lower left',bbox_to_anchor=(.214,.037),frameon=False,fontsize=10)
    fig.text(.218,.014,'Gray: retained QC flags (not marked). Symbols cover both directions; negative estimates require model review.\n'
             'Stars are white on dark cells and black on light cells. Panels: 29 blood / 28 biochemical / 25 other traits.\n'
             'Nominal P < 0.05 does not control multiple testing; point estimates do not test differences between annotations or cells.',fontsize=8.5)
    fig.savefig(out/'foodie82_FPraw_FP10_NDR_heatmap.png',dpi=180)
    fig.savefig(out/'foodie82_FPraw_FP10_NDR_heatmap.pdf')
    plt.close(fig)
    assert hashlib.sha256(source.read_bytes()).hexdigest()==original_hash
    record=dict(source=str(source),source_sha256=original_hash,source_unchanged=True,
                output_scope='plotting only; no regression, P, q or QC values changed',
                shared_half_range=lim,color_center=1,global_BH_tests=5166,counts=counts,
                dots='QC-unflagged nominal P<0.05 and global q>=0.05',
                dot_facecolor=dot_face,dot_edgecolor=dot_edge,
                stars='QC-unflagged global BH q<0.05; includes positive and negative estimates',
                negative_estimate_interpretation='Not negative biological heritability; review needed',
                original_figure_preserved=True,star_color_rule='white if background relative luminance <0.40; black otherwise')
    (out/'plot_validation.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record,indent=2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    main(args.root,args.out)
