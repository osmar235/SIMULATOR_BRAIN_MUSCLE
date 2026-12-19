from pathlib import Path
P=Path(__file__).resolve().parents[1]
D=P/'inputs/polarity'
import os
os.environ['MPLCONFIGDIR']=str(P/'cache')
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np,pandas as pd
from PIL import Image
from io import BytesIO
navy='#102E45';blue='#2066A5'; gold='#BC4A17'; teal='#00766D';grey='#516C7C'
grid='#DCE6EB'; tint='#E5F3F2'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8.4,'axes.labelcolor':navy,'text.color':navy,
'axes.edgecolor':'#9CB1BB','xtick.color':grey,'ytick.color':grey,'axes.spines.top':False,'axes.spines.right':False,
'xtick.major.size':2.5,'ytick.major.size':2.5,'axes.linewidth':.6,'pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False})
m=pd.read_csv(D/'comparison.csv')
spec=pd.read_csv(D/'spectra.csv')
def style(ax,n,title):
 ax.set_axisbelow(True)
 ax.grid(axis='y',lw=.48,color=grid)
 ax.set_title(title,loc='left',fontsize=9.4,pad=8,fontweight='bold')
 ax.text(-.19,1.06,n,transform=ax.transAxes,weight='bold',fontsize=11)
def write(fig,name):
 for suffix in ['png','pdf']:
  fig.savefig(P/f'figures/{name}.{suffix}',dpi=320,facecolor='white')
 plt.close(fig)
fig,axes=plt.subplots(2,2,figsize=(7.18,5.35))
fig.subplots_adjust(left=.108,right=.977,top=.895,bottom=.108,wspace=.34,hspace=.52)
for j,arm in enumerate('AB'):
 ax=axes[0,j]
 title=['External alpha drive off','External alpha drive on'][j]
 style(ax,'ab'[j],title)
 ax.axvspan(7.5,13.5,color=tint,zorder=-3)
 for label,col,c,marker in [('Original','native',blue,'o'),('Sign-aligned','oriented',gold,'s')]:
  x=spec.query('arm==@arm and 3<=Hz<=19').groupby('Hz')[col]
  mean=x.mean();half=x.sem()*2.06865761
  ax.fill_between(mean.index,mean-half,mean+half,color=c,alpha=.16,lw=0)
  ax.plot(mean.index,mean,color=c,marker=marker,ms=2.6,lw=1.2,label=label)
 ax.set(xticks=[3,5,8,10,13,16,19],xlim=(2.8,19.2),xlabel='Frequency (Hz)',ylabel='Coherence')
 if j==0:
  ax.set_ylim(0,.050)
  ax.set_yticks([0,.01,.02,.03,.04,.05])
 else:ax.set_ylim(0,1.04)
 if j==0:fig.legend(*ax.get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.5,1.007),ncol=2,fontsize=8.5)
 ax=axes[1,j]
 style(ax,'cd'[j],['Drive off, 8 to 13 Hz','Drive on, 8 to 13 Hz'][j])
 rows=m[m.arm==arm]
 a,b=rows.brainemg_MSC.to_numpy(),rows.brainemg_aligned_MSC.to_numpy()
 for first,end in zip(a,b):
  ax.plot([0,1],[first,end],lw=.69,color='#91AAB9',alpha=.77)
 ax.plot([0,1],[a.mean(),b.mean()],lw=1.75,color=navy)
 for k,(vals,c,marker) in enumerate([(a,blue,'o'),(b,gold,'s')]):
  ax.scatter(np.full(len(vals),k),vals,s=9,color=c,alpha=.67,marker=marker,zorder=4)
  ax.scatter(k,vals.mean(),color=navy,edgecolor='white',lw=.6,marker='D',s=31,zorder=5)
  ax.text(k+(.078 if k else -.078),vals.mean(),f'{vals.mean():.4f}',ha='left' if k else 'right',va='center',weight='bold',fontsize=8)
 ax.set(xlim=(-.51,1.51),xticks=[0,1],xticklabels=['Original','Sign-aligned'],ylabel='Mean coherence')
 lo,hi=a.min(),max(a.max(),b.max())
 ax.set_ylim(*( (0,hi*1.13) if j==0 else (min(lo,.74)-.025,1) ))
fig.text(.54,.012,'24 paired seeds per condition    •    Diamonds show means    •    Vertical scales differ',ha='center',color=grey,fontsize=7.6)
write(fig,'FigS15')
