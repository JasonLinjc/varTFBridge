"""Plot archived set-specific cumulative posterior in rank order."""
import csv
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

folder = Path(sys.argv[1])
def records(name):
    with (folder/name).open() as stream:
        return list(csv.DictReader(stream, delimiter='\t'))

members = records('cs_members.tsv')
groups = [
    ('SuSiE L6', [float(x['L6_alpha']) for x in records('susie_alpha.tsv')], '#11665a'),
    ('FINEMAP k = 7', [float(x['FINEMAP_k7_set_prob']) for x in members if x['FINEMAP_k7_set_prob']!='NA'], '#8f491b'),
    ('FINEMAP k = 8', [float(x['FINEMAP_k8_set_prob']) for x in members if x['FINEMAP_k8_set_prob']!='NA'], '#445e91')
]
fig,ax=plt.subplots(figsize=(7,3.7),layout='constrained')
ax.axhline(.95,color='#888888',ls='--',lw=.9)
for label,values,color in groups:
    y=np.cumsum(sorted(values,reverse=True));x=np.arange(1,len(y)+1)
    ax.plot(x,y,color=color,label=f'{label}  ({len(y)} variants)',lw=1.8)
    ax.scatter([1,2,x[-1]],[y[0],y[1],y[-1]],color=color,s=26,zorder=3)
ax.set(xscale='log', xlim=(.95,61),ylim=(.32,1.01), xlabel='Variants ranked by posterior within each set', ylabel='Cumulative within-set posterior',title='IRF  |  Credible sets containing rs563995')
ax.set_xticks([1,2,5,10,20,40,54],labels=['1','2','5','10','20','40','54']);ax.minorticks_off()
ax.spines[['top','right']].set_visible(False)
ax.legend(frameon=False,loc='lower right')
fig.savefig(folder/'credible_sets.pdf')
