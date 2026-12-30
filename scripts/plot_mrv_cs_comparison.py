"""Plot spatial context, conditional CS membership and matched AI for the MRV pilot."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.ticker import FuncFormatter
from matplotlib.patches import Patch

OUT=Path(__file__).resolve().parents[1]/'reports/cs_member_review_20261104'


def read(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def main():
    data=sorted(read('four_member_comparison.tsv'),key=lambda r:int(r['key'].split(':')[1]))
    ai=read('four_member_AI.tsv')
    ids=[r['rsid'] for r in data]
    fig=plt.figure(figsize=(11.4,7.2))
    gs=fig.add_gridspec(2,2,left=.145,right=.96,top=.84,bottom=.16,height_ratios=[1.15,1],width_ratios=[.94,1.12],hspace=.60,wspace=.42)
    a=fig.add_subplot(gs[0,:]);b=fig.add_subplot(gs[1,0]);c=fig.add_subplot(gs[1,1])
    fig.text(.06,.956,'Four variants in the MRV credible set',size=22,weight='bold')
    fig.text(.06,.905,'K562  /  GRCh38 chr14  /  matched single-allele sequence predictions',size=11,color='#465865')
    a.set_title('A   Genomic position and marginal FINEMAP PIP',loc='left',weight='bold',fontsize=12)
    a.set_xlim(23277700,23287200);a.set_ylim(-.12,1.03)
    for r in data:
        x=int(r['key'].split(':')[1]);y=float(r['original_pip'])
        color='#126e67' if r['footprint'] else '#596c82'
        a.vlines(x,float(r['pip_min']),float(r['pip_max']),color=color,lw=3)
        a.scatter(x,y,color=color,s=42,zorder=4)
    a.axvspan(23280398+.5,23280432+.5,color='#8ed9bd')
    a.annotate('rs10133795  ·  FOODIE footprint',(23280407,.80831),xytext=(23280800,.90),color='#126e67',fontsize=10,arrowprops={'arrowstyle':'-','color':'#126e67'})
    a.annotate('rs8004215 / rs8022680\n1 bp apart, r² = 1',(23278729,.095),xytext=(23278070,.34),fontsize=10,arrowprops={'arrowstyle':'-','color':'#596c82'})
    a.annotate('rs2295124',(23286389,.009),xytext=(23285270,.20),fontsize=10,arrowprops={'arrowstyle':'-','color':'#596c82'})
    a.set_ylabel('Marginal PIP');a.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{int(x):,}'))
    a.set_xlabel('hg38 genomic position (1-based)')
    a.text(.99,.99,'Dot: original fit   ·   line: six-repeat range',ha='right',va='top',transform=a.transAxes,color='#596c82',fontsize=9)
    b.set_title('B   Target 95% credible set',loc='left',weight='bold',fontsize=11)
    bmat=np.array([[r[k]=='True' for k in ['k1_member','k2_member']] for r in data])
    b.imshow(bmat,aspect='auto',cmap=ListedColormap(['#e9ecee','#b8ddcf']),vmin=0,vmax=1)
    for i in range(4):
        for k in range(2):b.text(k,i,'In set' if bmat[i,k] else 'Outside',ha='center',va='center',fontsize=10)
    b.set_xticks([0,1],['Model k = 1','Model k = 2']);b.set_yticks(range(4),ids,fontsize=9)
    c.set_title('C   ALT effect across six model readouts',loc='left',weight='bold',fontsize=11)
    assays=[('chrombpnet','ATAC'),('chrombpnet','DNASE'),('cherimoya','ATAC'),('cherimoya','DNASE'),('legnet','LentiMPRA'),('malinois','MPRA')]
    mat=np.zeros((4,6))
    for i,rs in enumerate(ids):
        for k,(model,assay) in enumerate(assays):
            x=next(x for x in ai if x['gwfm_ids']==rs and x['model']==model and x['assay']==assay)
            if x['legacy_robust']=='True':mat[i,k]=np.sign(float(x['effect']))
    c.imshow(mat,aspect='auto',cmap=ListedColormap(['#eebd97','#eaedef','#92c9bc']),vmin=-1,vmax=1)
    for i in range(4):
        for k in range(6):c.text(k,i,('+' if mat[i,k]>0 else '−' if mat[i,k]<0 else '·'),ha='center',va='center',size=13)
    c.set_yticks(range(4),ids,fontsize=8);c.set_xticks(range(6),['CB ATAC','CB DNase','Ch ATAC','Ch DNase','LegNet','Malinois'],rotation=30,ha='right',fontsize=8)
    fig.text(.06,.054,'C   + / − = consistently signed gain / loss under the project orientation and position checks. A dot marks a discordant or neutral readout.',fontsize=9,color='#465865')
    fig.text(.06,.030,'      CB = ChromBPNet. Ch = Cherimoya. Directional agreement has no minimum effect-size threshold. Accessibility is tested at the center only.',fontsize=9,color='#465865')
    for ax in [a,b,c]:
        for side in ['top','right']:ax.spines[side].set_visible(False)
    plt.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none'})
    for ext in ['png','pdf','svg']:fig.savefig(OUT/f'MRV_four_members.{ext}',dpi=175)
    plt.close(fig)


if __name__=='__main__':
    main()
