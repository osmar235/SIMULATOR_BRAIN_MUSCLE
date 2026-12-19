"""Draw existing scalar estimates only. No signal processing or fitting."""
from pathlib import Path
import os, shutil
P=Path(__file__).resolve().parents[1]
os.environ.update(MPLCONFIGDIR=str(P/'cache/mpl'),MPLBACKEND='Agg')
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
src=P/'source'
out=P/'figures'
for d in (src,out): d.mkdir(exist_ok=True)
def data(n): return pd.read_csv(src/f'{n}.csv')
z=data('summary').query("window=='central' and arm=='all'").sort_values('sec')
s=z[z.dist==-1]
b=s[s.level=='B1']
t=b.sec.to_numpy()
navy='#16354B'
teal='#00796F'
orange='#C55221'
blue='#4276AD'
gray='#617585'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelcolor':navy,'axes.edgecolor':'#a2b4c1','axes.spines.top':False,'axes.spines.right':False,'text.color':navy,'axes.titlecolor':navy,'xtick.color':navy,'ytick.color':navy,'axes.titleweight':'bold','axes.titlesize':11,'pdf.fonttype':42,'axes.axisbelow':True,'legend.frameon':False})
def save(f,n):
    for ext in ['png','pdf']: f.savefig(out/(n+'.'+ext),bbox_inches='tight',pad_inches=.1,dpi=220)
    plt.close(f)
def style(a,title,y):
    a.set_title(title,loc='left',pad=12)
    a.set_ylabel(y)
    a.grid(axis='y',color='#dde6eb',lw=.7)
def time(a):
    a.set_xticks(range(len(t)),t)
    a.set_xlabel('Recording duration (s)')
    a.set_xlim(-.25,7.25)
def series(a,r,k,name,c,m):
    x=np.arange(len(r))
    a.fill_between(x,100*r[k+'_lo'].values,100*r[k+'_hi'].values,color=c,alpha=.12,lw=0)
    a.plot(x,100*r[k].values,marker=m,c=c,label=name,lw=2,ms=5)
f,ax=plt.subplots(1,2,figsize=(10,4.35),layout='constrained')
for a,k,title,y in zip(ax,['rect','flip'],['a   Rectification advantage','b   Change in ranking'],['Records with R > I (%)','Pairs with different rankings (%)']):
    style(a,title,y)
    for d,c,m in zip([0,4,8,12],[teal,orange,blue,navy],['o','s','^','x']):
        series(a,z[(z.dist==d)&(z.level=='B1')],k,str(d)+' mm',c,m)
    time(a)
    a.set_ylim(-2,103 if k=='rect' else 58)
ax[0].legend(ncol=2,loc='center right',fontsize=9)
save(f,'FigS7')
f,ax=plt.subplots(1,2,figsize=(10.4,4.45),layout='constrained')
a=ax[0]
style(a,'a   Conditional repeatability','Same ranking on repeat (%)')
a.axhline(90,ls=':',c=gray)
series(a,b,'ii','Interference',teal,'o')
series(a,b,'rr','Rectified',orange,'s')
a.set_ylim(0,105)
a=ax[1]
style(a,'b   Change in ranking','Different rankings (%)')
series(a,s[s.level=='background'],'flip','Background alone',gray,'^')
series(a,b,'flip','New realization',navy,'o')
series(a,b,'observer_only','New background only',orange,'x')
a.lines[-1].set_linestyle('--')
a.set_ylim(0,65)
for a in ax:
    time(a)
    a.legend(loc='upper center',bbox_to_anchor=(.5,-.20),fontsize=9,ncol=1)
save(f,'FigS8')
lev=['clean','5dB','0dB','-5dB','B1','-10dB','-15dB','-20dB','background']
labels=['Source only','+5 dB','0 dB','−5 dB','Calibrated','−10 dB','−15 dB','−20 dB','Background only']
for name,k,title,cap in [('FigS1','rr','Conditional repeatability of the rectification advantage (%)',100),('FigS2','flip','Pairs with different rankings (%)',55)]:
    f,a=plt.subplots(figsize=(9.5,5.7),layout='constrained')
    def matrix(m): return s.pivot(index='level',columns='sec',values=m).loc[lev,t].values*100
    x=matrix(k)
    cmap=LinearSegmentedColormap.from_list('seq',['#f3f7fa','#b6dfd8','#368c88','#103753'] if k=='rr' else ['#f9f5e8','#efbf89','#cb612b','#822510'])
    a.imshow(x,aspect='auto',vmin=0,vmax=cap,cmap=cmap)
    a.set_xticks(np.arange(len(t)),t)
    a.set_yticks(np.arange(len(lev)),labels)
    a.get_yticklabels()[4].set_weight('bold')
    a.set_title(title,loc='left',pad=12)
    a.set_xlabel('Recording duration (s)',labelpad=8)
    for (i,j),v in np.ndenumerate(x):
        suffix=''
        if k=='rr' and v>=90: suffix='*' if matrix('rr_lo')[i,j]>=90 else '†'
        a.text(j,i,f'{v:.1f}'+suffix,va='center',ha='center',color='white' if v>cap*.61 else navy,weight='bold' if i==4 else 'normal',fontsize=11)
    for y in [3.5,4.5,7.5]: a.axhline(y,c='white',lw=2)
    a.tick_params(length=0,pad=7)
    for sp in a.spines.values(): sp.set_visible(False)
    save(f,name)

