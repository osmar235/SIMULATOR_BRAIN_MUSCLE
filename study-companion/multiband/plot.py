"""Supplementary Figs. 26 to 28. Reads estimates only."""
from pathlib import Path
import os
P=Path(__file__).resolve().parent
os.environ.setdefault('MPLCONFIGDIR',str(P.parent/'cache'))
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap,Normalize
import numpy as np,pandas as pd
out=P.parent/'figures';out.mkdir(exist_ok=True)
ink='#14354a';grid='#dce5e8';gray='#596f7c';blue='#1369a1';red='#b8491a';green='#007364';purple='#784899'
mpl.rcParams.update({'font.size':8.6,'font.family':'DejaVu Sans','axes.labelcolor':ink,'text.color':ink,'axes.titlecolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'xtick.major.size':0,'ytick.major.size':0,'pdf.fonttype':42,'legend.frameon':False,'legend.fontsize':8.0})
def read(n):return pd.read_csv(P/(n+'.csv'),float_precision='round_trip').set_index(['channel','design','arm','features','task'])
a=read('accuracy');g=read('gains')
def save(f,n):
 for ext in ['.png','.pdf']:f.savefig(out/(n+ext),dpi=400,metadata={'Creator':'BrainEMG'})
 plt.close(f)
def label(f,x,y,p,t):
 f.text(x,y,p,fontsize=12,fontweight='bold');f.text(x+.04,y,t,fontsize=9.2,fontweight='bold')
def dot(ax,r,y,col,marker='o',tx=101):
 ax.plot([r.lo,r.hi],[y,y],lw=1.6,color=col,solid_capstyle='round')
 ax.plot(r['mean'],y,marker,color=col,mec='white',mew=.55,ms=5.4)
 ax.text(tx,y,f"{r['mean']:.1f}".replace('-','−'),ha='right',va='center',color=col,weight='bold',fontsize=7.7)
def axes(f,place,rows,second=False):
 ax=f.add_axes(place)
 ax.set_axisbelow(True);ax.grid(axis='x',lw=.6,color=grid)
 ax.set(xlim=(30,102),ylim=(len(rows)-.48,-.52),xticks=[30,50,70,90],yticks=range(len(rows)),yticklabels=rows if not second else [],xlabel='Balanced accuracy (%)')
 ax.axvline(50,color=gray,lw=.8,ls='--')
 return ax
modes=['nominal','matched']
key='M1_PMRF'
for n in (26,27):
 f=plt.figure(figsize=(7.52,5.45 if n==26 else 4.83))
 for j,mode in enumerate(modes):
  label(f,.192+.418*j,.936,'ab'[j],['10% amplitude reduction','Matched power loss'][j])
  if n==26:
   ax=axes(f,[.20+j*.418,.548,.363,.34],['Alpha','Beta','Low gamma','Alpha + beta','All three bands'],j)
   for i,feat in enumerate(['alpha','beta','gamma','ab','abg']):
    dot(ax,a.loc[('EMG_I',mode,'full',feat,key)],i,[gray,blue,gray,green,gray][i])
  else:
   ax=axes(f,[.20+j*.418,.201,.363,.69],['Alpha','Beta','Low gamma','Band withheld'],j)
   ax.axhspan(2.55,3.48,color='#edf5f4',zorder=-1)
   for i,arm in enumerate(['alpha','beta','gamma','pooled']):
    for k,(task,col,mark) in enumerate(zip(['M1_zero','PMRF_zero',key],[blue,red,green],['o','s','D'])):
     dot(ax,a.loc[('EMG_I',mode,arm,'ab' if i==3 else arm,task)],i+(k-1)*.275,col,mark)
 if n==26:
  label(f,.02,.391,'c','Change in accuracy after adding alpha to beta')
  ax=f.add_axes([.31,.113,.655,.228])
  ax.set_axisbelow(True);ax.grid(axis='x',lw=.6,color=grid)
  ax.set(xlim=(-11,12),ylim=(2.54,-.56),xticks=range(-10,11,5),yticks=range(3),yticklabels=['All frequencies','Alpha and beta only','Band withheld'],xlabel='Paired difference (percentage points)')
  ax.axvline(0,color=gray,lw=.8,ls='--')
  for j,mode in enumerate(modes):
   for i,arm in enumerate(['full','ab','pooled']):
    dot(ax,g.loc[('EMG_I',mode,arm,'ab',key)],i+(j-.5)*.38,[green,purple][j],['o','s'][j],11.8)
  handles=[Line2D([],[],color=c,marker=m,label=l,ms=4,lw=1.3) for c,m,l in [(green,'o','10% reduction'),(purple,'s','Matched loss')]]
  f.legend(handles=handles,ncol=2,loc='center right',bbox_to_anchor=(.992,.399),columnspacing=1.3,handlelength=1.45)
 else:
  handles=[Line2D([],[],color=c,marker=m,label=l,ms=4,lw=1.3) for c,m,l in [(blue,'o','M1 vs. control'),(red,'s','PMRF vs. control'),(green,'D','M1 vs. PMRF')]]
  f.legend(handles=handles,ncol=3,loc='lower center',bbox_to_anchor=(.55,.002))
 save(f,'FigS'+str(n))
f=plt.figure(figsize=(7.52,5.18))
rows=[('full',feat) for feat in ['alpha','beta','gamma','ab','abg']]+[('ab','ab'),('alpha','alpha'),('beta','beta'),('gamma','gamma'),('pooled','ab')]
names=['Alpha','Beta','Low gamma','Alpha + beta','All three','Alpha + beta','Alpha','Beta','Low gamma','Alpha + beta']
cmap=LinearSegmentedColormap.from_list('acc',[(0,'#e4a174'),(.33333,'#f1f5f7'),(.66,'#9bced2'),(1,'#005366')])
for j,mode in enumerate(modes):
 label(f,.29+.352*j,.937,'ab'[j],['10% amplitude reduction','Matched power loss'][j])
 ax=f.add_axes([.289+.352*j,.195,.329,.7])
 x=np.array([[a.loc[(ch,mode,arm,feat,key)]['mean'] for ch in ['EMG_I','EMG_R','EEG_I','EEG_R']] for arm,feat in rows])
 im=ax.imshow(x,aspect='auto',cmap=cmap,norm=Normalize(30,90))
 for m,n in np.ndindex(x.shape):
  ax.text(n,m,f'{x[m,n]:.1f}',ha='center',va='center',weight='bold',fontsize=8.2,color='white' if x[m,n]>77 else ink)
 ax.set(xticks=range(4),xticklabels=['I','R','I','R'],yticks=range(10),yticklabels=names if not j else [])
 for h in (4.5,5.5,8.5):ax.axhline(h,color='white',lw=2.3)
 ax.axvline(1.5,color='white',lw=1.4)
 for pos,txt in [(.25,'EMG-EMG'),(.75,'EEG-EMG')]:ax.text(pos,-.111,txt,ha='center',transform=ax.transAxes,weight='bold',fontsize=8.2)
f.text(.008,.906,'Reduction',fontsize=8,weight='bold');f.text(.275,.906,'Readout',ha='right',fontsize=8,weight='bold')
for i,txt in [(2,'All\nfrequencies'),(5,'8 to <30 Hz'),(7,'One band'),(9,'Withheld')]:
 f.text(.008,.86-.07*i,txt,va='center',color=green,weight='bold',fontsize=8)
bar=f.colorbar(im,cax=f.add_axes([.49,.034,.476,.024]),orientation='horizontal',ticks=[30,40,50,60,70,80,90])
bar.outline.set_visible(False);bar.ax.tick_params(labelsize=7.5,pad=2)
f.text(.461,.037,'Balanced accuracy (%)',ha='right',fontsize=8.2)
save(f,'FigS28')
