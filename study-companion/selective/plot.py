"""Render Fig. 9 and Supplementary Figs. 23 and 24 from saved data only."""
from pathlib import Path
import os
P=Path(__file__).resolve().parent
os.environ.setdefault('MPLCONFIGDIR',str(P.parent/'cache'))
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
import numpy as np,pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
out=P.parent/'figures';out.mkdir(exist_ok=True)
def read(f):return pd.read_csv(P/(f+'.csv'))
e=read('exploration/classify');r=read('test/classification');v=read('test/coherence_effects');d=read('test/test')
ink='#14354a';grid='#dce5e8';gray='#596f7c';blue='#1369a1';red='#b8491a';green='#007364';purple='#784899'
mpl.rcParams.update({'font.size':8.5,'font.family':'DejaVu Sans','axes.labelcolor':ink,'text.color':ink,'axes.titlecolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'xtick.major.size':0,'ytick.major.size':0,'pdf.fonttype':42,'legend.frameon':False,'legend.fontsize':8})
def save(f,n):
 for ext in ['pdf','png']:f.savefig(out/(n+'.'+ext),dpi=320,facecolor='white')
 plt.close(f)
def header(a,l,t):
 a.text(-.145,1.105,l,transform=a.transAxes,va='bottom',ha='left',fontsize=12,weight='bold')
 a.text(-.045,1.115,t,transform=a.transAxes,va='bottom',ha='left',fontsize=9.3,weight='bold')
 a.set_axisbelow(True)
def guide(a):
 a.set(xlim=(-.35,2.35),ylim=(30,100),xticks=[0,1,2],xticklabels=['5','7.5','10'],yticks=[30,50,70,90])
 a.set_ylabel('Balanced accuracy (%)');a.set_xlabel('Amplitude reduction (%)')
 a.grid(axis='y',color=grid,lw=.6)
 a.axhline(50,c=gray,lw=.9,ls=(0,(3,2)))
def line(a,z,c,m,dx,name):
 z=z.sort_values('dose')
 assert len(z)==3
 y=z['mean'].to_numpy()
 a.errorbar(np.arange(3)+dx,y,yerr=[y-z.lo,z.hi-y],color=c,fmt=m+'-',ms=4.4,lw=1.25,elinewidth=1.1,capsize=2.5,label=name)
def mark(c,l,m):return Line2D([],[],color=c,ls='',marker=m,label=l,ms=5)
def key(a,where='lower left'):
 a.legend(loc=where,ncol=2,borderpad=0,handlelength=1.1,handletextpad=.5,columnspacing=1.1,bbox_to_anchor=(0,-.025))
def delta(a,dose,raw=False):
 t=d.query("emg=='I' and design=='nominal' and dose==@dose")
 threshold=r.query("emg=='I' and design=='nominal' and task=='source' and dose==@dose").iloc[0].threshold*1000
 a.set_axisbelow(True);a.grid(axis='x',color=grid,lw=.65)
 a.axvline(0,c=gray,lw=.8)
 a.axvline(threshold,c=red,lw=1.15,ls=(0,(3,2)))
 for i,(name,c,m) in enumerate([('M1',green,'o'),('PMRF',purple,'s'),('zero',gray,'D')]):
  y=2-i
  x=t.loc[t.source==name,'delta'] if name!='zero' else t.loc[t.source=='M1','sham']
  assert len(x)==60 and x.min()>-.083 and x.max()<.045
  a.scatter(1000*x,y+.212*np.sin(2.4*np.arange(60)),s=11,c=c,alpha=.42,lw=0)
  b=v.query("design=='nominal' and emg=='I' and dose==@dose and measure==@name").iloc[0]
  a.plot([1000*b.lo,1000*b.hi],[y,y],color=ink,lw=1.8)
  a.scatter(1000*b['mean'],y,s=28,marker=m,c=c,lw=.65,edgecolor='white',zorder=5)
 a.set(ylim=(-.5,2.54),xlim=(-83,45),yticks=[0,1,2],yticklabels=['Control','PMRF','M1'],xticks=[-80,-60,-40,-20,0,20,40])
 a.set_xlabel('Change in coherence (× 10⁻³)')
def layout():
 f,aa=plt.subplots(2,2,figsize=(7.75,5.80))
 f.subplots_adjust(left=.114,right=.975,bottom=.094,top=.907,wspace=.365,hspace=.63)
 return f,aa.flat
def main():
 f,aa=layout();a,b,c,h=aa
 for i,t in enumerate(['Response to a 10% reduction','Each projection versus control','M1 versus PMRF at equal reductions','M1 versus PMRF at equal power loss']):header(aa[i],'abcd'[i],t)
 delta(a,10)
 for ax in [b,c,h]:guide(ax)
 line(b,r.query("task=='M1_zero'"),green,'o',-.065,'M1')
 line(b,r.query("task=='PMRF_zero'"),purple,'s',.065,'PMRF')
 key(b)
 q=r.query("task=='source'")
 line(c,q.query("design=='nominal' and emg=='I'"),blue,'o',-.065,'Interference')
 line(c,q.query("design=='nominal' and emg=='R'"),red,'s',.065,'Rectified')
 key(c)
 line(h,q.query("design=='matched' and emg=='I'"),blue,'o',0,'Interference')
 h.set_xlabel('PMRF amplitude reduction (%)')
 h.legend(loc='lower left',borderpad=0,handlelength=1.2)
 for ax,z in [(b,r.query("task=='M1_zero'")),(c,q.query("design=='nominal' and emg=='I'")),(h,q.query("design=='matched' and emg=='I'"))]:
  for i,val in enumerate(z.sort_values('dose').itertuples()):
   ax.text(i-(.065 if ax!=h else 0),val.hi+2.5,f'{val.mean:.1f}',ha='center',color=green if ax==b else blue,weight='bold',fontsize=8)
 save(f,'Fig9')
def expl():
 f,aa=layout()
 t=read('exploration/effects')
 for j,(band,desc) in enumerate([('low','5 to 10 Hz'),('beta','13 to 29 Hz')]):
  a=aa[j];header(a,'ab'[j],'Change in coherence, '+desc)
  a.set(xlim=(-20,6),ylim=(-.7,4.1),xticks=[-20,-15,-10,-5,0,5],yticks=[3,2,1,0],yticklabels=['EEG, I','EEG, R','Pair, I','Pair, R'])
  a.axvline(0,color=gray,lw=.9);a.grid(axis='x',color=grid,lw=.6)
  a.set_xlabel('Change in coherence (× 10⁻³)')
  for lab,c,m,dy in [('M1',green,'o',.135),('PMRF',purple,'s',-.135)]:
   z=t.query("condition==@lab and band==@band and noise=='fixed'").sort_values(['pair','emg'])
   x=z['mean'].values
   a.errorbar(1000*x,np.arange(3,-1,-1)+dy,xerr=1000*np.array([x-z.lo,z.hi-x]),color=c,fmt=m,ms=4,capsize=2,lw=1.2,label=lab)
  a.legend(loc='upper left',ncol=2,borderpad=0,handlelength=1.1)
  b=aa[j+2];header(b,'cd'[j],'Source classification, '+desc)
  b.set(xticks=[30,50,70,90],xlim=(22,103),ylim=(-.55,4.6),yticks=[4,3,2,1,0],yticklabels=['5%, fixed','5%, new','Equal, fixed','Equal, new','Control'])
  b.set_xlabel('Balanced accuracy (%)');b.axvline(50,color=gray,ls='--',lw=1)
  for i,(ds,no) in enumerate([('5pct','fixed'),('5pct','new'),('equal','fixed'),('equal','new'),('sham','new')]):
   z=e.query("features=='all' and band==@band and noise==@no and design==@ds").iloc[0]
   b.plot([z.null025,z.null975],[4-i]*2,color='#d5e0e8',lw=6,solid_capstyle='round')
   b.scatter(z['mean'],4-i,c=gray if i==4 else blue if no=='fixed' else red,marker='o' if no=='fixed' else 's',s=35,lw=.8,edgecolor='white',zorder=4)
   b.text(87 if z['mean']>86 else 99,4-i,f"{z['mean']:.1f}",ha='right',va='center',fontsize=8,color=ink,weight='bold' if z.holm<.05 else 'normal')
 save(f,'FigS23')
def detail():
 f,aa=layout()
 for i,dose in enumerate([5,7.5]):
  a=aa[i];header(a,'ab'[i],f'Response to a {dose}% reduction');delta(a,dose)
 a=aa[2];header(a,'c','Beta power lost from the command')
 p=read('test/power').query("metric=='power_loss_pct' and design=='nominal'")
 a.set(xlim=(0,23.9),ylim=(-.62,2.8),yticks=[2,1,0],yticklabels=['5%','7.5%','10%'],xticks=[0,5,10,15,20])
 a.set_xlabel('Power loss (%)');a.grid(axis='x',lw=.65,color=grid)
 for src,c,dy in [('M1',green,.163),('PMRF',purple,-.163)]:
  z=p.query('source==@src').sort_values('dose')
  y=np.array([2,1,0])+dy
  a.barh(y,z['mean'],.22,color=c,label=src)
  for yy,val in zip(y,z['mean']):a.text(val+.38,yy,format(val,'.2f' if val>1 else '.3f'),fontsize=8,va='center',color=c)
 a.legend(loc='upper right',borderpad=0,handlelength=1.1,ncol=2)
 a=aa[3];header(a,'d','One decision rule for all reductions')
 y=r.query("task=='pooled' and design=='nominal' and emg=='I'").sort_values('dose')
 guide(a)
 for name,c,m,dy,lab in [('sensitivity',green,'o',-.045,'M1'),('specificity',purple,'s',.045,'PMRF'),('mean',blue,'D',0,'Mean')]:
  a.plot(np.arange(3)+dy,y[name],m+'-',ms=4.5,c=c,lw=1.2,label=lab)
 a.legend(loc='lower center',borderpad=0,ncol=3,handlelength=1,handletextpad=.5,columnspacing=1)
 save(f,'FigS24')
if __name__=='__main__':main();expl();detail()
