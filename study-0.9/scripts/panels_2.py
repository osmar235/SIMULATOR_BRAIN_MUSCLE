from pathlib import Path
P=Path(__file__).resolve().parents[1];C=P/'cache';S=P/'source';F=P/'figures'
import os
os.environ.update(MPLCONFIGDIR=str(C/'mpl'),MPLBACKEND='Agg')
import numpy as np,pandas as pd
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

ink='#16354b';colors=['#4276ad','#c55221','#00796f'];markers='os^'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelcolor':ink,'axes.edgecolor':'#a2b4c1','axes.spines.top':False,'axes.spines.right':False,'text.color':ink,'axes.titlecolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.titleweight':'bold','axes.titlesize':11,'pdf.fonttype':42,'axes.axisbelow':True,'legend.frameon':False})
mods=['original','matched','fixed'];labels=['Isotropic','MyoGen, equal lengths','MyoGen, fixed ends']
def save(f,name):
 for ext in ['pdf','png']:f.savefig(F/(name+'.'+ext),dpi=235,bbox_inches='tight',pad_inches=.12)
 f.savefig(C/(name+'.png'),dpi=90,bbox_inches='tight')
 plt.close(f)
def label(a,s,y,x='Midpoint offset (mm)'):
 a.set_title(s,loc='left',pad=12);a.set_ylabel(y);a.set_xlabel(x);a.grid(axis='y',color='#dde6eb')
def line(a,x,d,k,j,l,mul=1):
 a.fill_between(x,d[k+'_lo'].values*mul,d[k+'_hi'].values*mul,color=colors[j],alpha=.13,lw=0)
 a.plot(x,d[k].values*mul,color=colors[j],lw=2,marker=markers[j],ms=5,label=l)
d=pd.read_csv(S/'p22_curves.csv').query("arm=='all'")
f,aa=plt.subplots(2,2,figsize=(9.8,7.3),layout='constrained')
for j,a in enumerate(aa.flat[:3]):
 r=d[d.model==mods[j]].sort_values('mm')
 for k,idx,title in [('I',2,'Interference'),('R',1,'Rectified')]:line(a,r.mm,r,k,idx,title)
 a.set_xticks([0,4,8,12]);a.set_ylim(0,.29)
 label(a,'abc'[j]+'   '+labels[j],'Beta coherence')
 a.legend(loc='upper left',fontsize=9)
a=aa[1,1];p=pd.read_csv(S/'p9_main.csv').query("group=='expanded'")
a.axhline(0,lw=1,ls='--',c=ink)
for j,(arm,lab) in enumerate(zip(['gain','adapt','myogen'],['Noise gain','Adaptation','MyoGen'])):
 r=p[p.family==arm].set_index('contrast').loc[['minus','center','plus']]
 x=np.arange(3)+(j-1)*.065
 a.errorbar(x,r.effect,yerr=[r.effect-r.lo,r.hi-r.effect],capsize=3,marker=markers[j],label=lab,color=colors[j],lw=1.6)
a.set_xticks(range(3),['−15','0','+15']);a.set_ylim(-.069,.19)
label(a,'d   Changing the discharge generator','Response difference')
a.legend(loc='upper center',fontsize=9)
save(f,'FigS10')
g=pd.read_csv(S/'p22_long_gate.csv')
f,aa=plt.subplots(2,2,figsize=(10,7),layout='constrained')
for i,(k,what,yl,mul) in enumerate([('prevalence','Initial advantage of rectification','Records (%)',100),('repR','Repeat advantage of rectification','Conditional probability (%)',100),('gainI','All seven positions','Gain over interference (× 10⁻³)',1000),('gainI','Six positions outside the center','Gain over interference (× 10⁻³)',1000)]):
 a=aa.flat[i];label(a,'abcd'[i]+'   '+what,yl,'Recording duration (s)')
 if i>1:a.axhline(0,lw=1,c=ink,ls='--');a.set_ylim(-8.6,2)
 else:a.set_ylim(0,103)
 for j,m in enumerate(mods):
  r=g[(g.model==m)&(g.distance==('off' if i==3 else 'all'))].sort_values('sec')
  line(a,np.arange(9),r,k,j,labels[j],mul)
 a.set_xticks(np.arange(9),r.sec)
 if i==0:a.legend(loc='upper right',fontsize=9)
save(f,'FigS9')
f,aa=plt.subplots(2,3,figsize=(10,5.5),layout='constrained',sharex=True,sharey=True)
with np.load(S/'example.npz') as z:
 for j,m in enumerate(mods):
  v=np.array([z[f'h_{m}_{p}'] for p in (3,6)])
  v=v/abs(v).max()
  for i,a in enumerate(aa[:,j]):
   x=np.arange(-100,200)/5
   a.plot(x,v[i].T,color=colors[j],alpha=.27,lw=.8)
   a.plot(x,v[i].mean(0),color='#152431',lw=1.8)
   a.set_xlim(-5,25);a.set_ylim(-1.06,1.06)
   if i==0:a.set_title('abc'[j]+'   '+labels[j],pad=12,loc='left')
   else:a.set_xlabel('Time from discharge (ms)')
   if j==0:a.set_ylabel(['Center','12 mm'][i]+'\nNormalized potential')
save(f,'FigS3')
