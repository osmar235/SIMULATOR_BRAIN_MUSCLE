"""Figures 10 and S25 from the archived synthetic estimates."""
from pathlib import Path
import os
P=Path(__file__).resolve().parent
os.environ.setdefault('MPLCONFIGDIR',str(P.parent/'cache'))
import matplotlib as mpl
mpl.use('Agg')
import numpy as np,pandas as pd
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
out=P.parent/'figures';out.mkdir(exist_ok=True)
def read(n):return pd.read_csv(P/(n+'.csv'),float_precision='round_trip')
a=read('accuracy');c=read('changes');p=read('power_summary');s=read('seed_changes')
ink='#14354a';grid='#dce5e8';gray='#596f7c';blue='#1369a1';red='#b8491a';green='#007364';purple='#784899'
mpl.rcParams.update({'font.size':8.4,'font.family':'DejaVu Sans','axes.labelcolor':ink,'text.color':ink,'axes.titlecolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'xtick.major.size':0,'ytick.major.size':0,'pdf.fonttype':42,'legend.frameon':False,'legend.fontsize':7.4,'xtick.major.pad':3,'ytick.major.pad':3})
def canvas(titles):
 f,ax=plt.subplots(2,2,figsize=(7.52,5.76))
 f.subplots_adjust(left=.091,right=.981,top=.929,bottom=.095,hspace=.545,wspace=.295)
 for i,v in enumerate(ax.flat):
  v.set_axisbelow(True);v.grid(axis='y',lw=.6,color=grid)
  v.text(-.169,1.085,'abcd'[i],transform=v.transAxes,weight='bold',fontsize=12)
  v.text(-.057,1.095,titles[i],transform=v.transAxes,weight='bold',fontsize=9.25)
 return f,ax.flat
def save(f,n):
 for ext in ['pdf','png']:f.savefig(out/(n+'.'+ext),dpi=320,facecolor='white')
 plt.close(f)
r=[90,75,50,25,10]
x=np.arange(5)
def ratio(v):
 v.axvspan(1.77,2.23,color='#ebf3f5',zorder=-3)
 v.set(xticks=x,xticklabels=[str(m)+'/'+str(100-m) for m in r],xlim=(-.35,4.35),xlabel='M1 / PMRF share of beta power (%)')
def chance(v,broad=False):
 v.set(ylim=(10,100) if broad else (30,100),yticks=[10,30,50,70,90] if broad else [30,50,70,90],ylabel='Balanced accuracy (%)')
 v.axhline(50,color=gray,ls=(0,(3,2)),lw=.9)
def line(v,z,col,m,k,dx=.0,scale=1,style='-'):
 z=z.set_index('m1').loc[r]
 y=z['mean'].values*scale
 v.errorbar(x+dx,y,yerr=np.stack([y-z.lo.values*scale,z.hi.values*scale-y]),color=col,marker=m,label=k,mec='white',mew=.78,ms=5.9,lw=1.4,ls=style,elinewidth=.94,capsize=2.3,zorder=3)
def leg(v,loc='upper center',n=2):
 v.legend(loc=loc,ncol=n,borderaxespad=.08,columnspacing=1.12,handletextpad=.42,handlelength=1.62,labelspacing=.3)
def five(titles):
 f=plt.figure(figsize=(7.52,6.94))
 ax=[f.add_axes([l,b,w,.196]) for l,b,w in [(.091,.741,.389),(.592,.741,.389),(.091,.419,.389),(.592,.419,.389),(.091,.096,.89)]]
 for i,v in enumerate(ax):
  v.set_axisbelow(True);v.grid(axis='y',lw=.6,color=grid)
  k=.389/.89 if i==4 else 1
  v.text(-.169*k,1.082,'abcde'[i],transform=v.transAxes,weight='bold',fontsize=11.5)
  v.text(-.057*k,1.09,titles[i],transform=v.transAxes,weight='bold',fontsize=9.2)
 return f,ax
f,(v,w,y,z,e)=five(['Loss of combined beta power','Intermuscular coherence','Each reduction versus control','M1 versus PMRF','Does the association transfer across mixtures?'])
for ax in [v,w,y,z]:ratio(ax)
v.set(ylim=(0,22),yticks=[0,5,10,15,20],ylabel='Power lost (%)')
w.axhline(0,lw=.9,ls='--',color=gray)
w.set(ylim=(-42,11),yticks=[-30,-20,-10,0,10],ylabel='Δ coherence (× 10⁻³)')
chance(y);chance(z)
for key,col,m,dx in [('M1',blue,'o',-.041),('PMRF',red,'s',.041)]:
 line(v,p.query("variable=='loss' and source==@key"),col,m,key)
 line(w,c.query("emg=='I' and source==@key"),col,m,key,dx,1000)
 line(y,a[(a.emg=='I')&(a.task==key+'_zero')],col,m,key,dx)
line(w,c.query("emg=='I' and source=='zero'"),gray,'^','Control',0,1000,':')
line(z,a.query("task=='M1_PMRF' and emg=='I'"),green,'o','Interference',-.04)
line(z,a.query("task=='M1_PMRF' and emg=='R'"),purple,'D','Rectified',.04,1,'--')
leg(v);leg(w,'lower center',3);leg(y);leg(z)
ratio(e);chance(e,True)
line(e,a.query("task=='M1_PMRF' and emg=='I'"),green,'o','Means estimated for each mixture',-.028)
line(e,a.query("task=='transfer' and emg=='I'"),gray,'s','Means fixed from Fig. 9c',.028,1,'--')
leg(e)
e.set_xlim(-.26,4.55)
for k,col in [('M1_PMRF',green),('transfer',gray)]:
 val=a.query("task==@k and emg=='I' and m1==10")['mean'].iloc[0]
 e.text(4.12,val,f'{val:.1f}%',va='center',color=col,weight='bold')
save(f,'Fig10')
f,(v,w,y,z)=canvas(['Responses at equal power','Decisions at equal power','Difference between reductions','Interference minus rectified'])
v.set(xticks=[0,1,2],xticklabels=['M1','PMRF','Control'],xlim=(-.45,2.45),ylim=(-46,40),yticks=[-40,-20,0,20,40],ylabel='Δ coherence (× 10⁻³)',xlabel='Projection reduced')
v.axhline(0,color=gray,lw=.9,ls='--')
pt=s.query("m1==50 and emg=='I'").sort_values('seed')
jit=np.random.default_rng(2).uniform(-.16,.16,30)
v.plot(np.stack([jit,1+jit]),pt[['M1','PMRF']].values.T*1000,color='#b9c8cf',lw=.6,alpha=.74)
for j,(n,col) in enumerate([('M1',blue),('PMRF',red),('zero',gray)]):
 h=pt[n].values*1000
 v.scatter(j+jit,h,s=14,alpha=.91,color=col,edgecolor='white',lw=.45,zorder=3)
 v.plot([j-.23,j+.23],[h.mean()]*2,c=ink,lw=2,zorder=4)
w.set(xlim=(27,93),xticks=[30,40,50,60,70,80,90],ylim=(-.5,2.59),yticks=[],xlabel='Balanced accuracy (%)')
w.grid(axis='x',lw=.6,color=grid)
w.axvline(50,ls='--',lw=.85,color=gray)
for j,(k,col,txt) in enumerate([('M1_PMRF',green,'M1 vs PMRF'),('PMRF_zero',red,'PMRF vs control'),('M1_zero',blue,'M1 vs control')]):
 b=a.query("emg=='I' and m1==50 and task==@k").iloc[0]
 w.text(27,j+.22,txt,color=col,weight='bold',size=8,backgroundcolor='white')
 w.text(93,j+.22,f"{b['mean']:.1f} [{b.lo:.1f}–{b.hi:.1f}]",ha='right',fontsize=8,backgroundcolor='white')
 w.plot([b.lo,b.hi],[j-.125]*2,color=col,lw=1.65)
 w.scatter(b['mean'],j-.125,color=col,s=31,edgecolor='white',linewidth=.85,zorder=3)
ratio(y);ratio(z);z.set(ylabel='Accuracy difference (pp)',ylim=(-12,39),yticks=[-10,0,10,20,30]);z.axhline(0,lw=.9,ls='--',color=gray)
y.set(ylabel='Δ M1 − Δ PMRF (× 10⁻³)',ylim=(-33,32),yticks=[-30,-15,0,15,30])
y.axhline(0,lw=.9,color=gray,ls='--')
zz=c.query("emg=='I' and source=='D'").copy()
zz.lo=zz.joint_lo.fillna(zz.lo);zz.hi=zz.joint_hi.fillna(zz.hi)
line(y,zz,ink,'o','Difference',0,1000)
line(z,read('I_minus_R').query("task=='M1_PMRF'"),purple,'D','Difference')
save(f,'FigS25')
