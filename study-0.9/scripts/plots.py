"""Render manuscript plots from archived contrasts. No signal generators or resampling."""
from pathlib import Path
P=Path(__file__).resolve().parents[1]
for folder in ['output','cache','figures']:(P/folder).mkdir(exist_ok=True)
C=P/'cache'; S=P/'source'; F=P/'figures'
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

from matplotlib.lines import Line2D
def read(n):return pd.read_csv(S/(n+'.csv'),float_precision='round_trip')
def panel(a,title,y='',zero=True):
 a.set_title(title,loc='left',pad=10)
 a.set_ylabel(y);a.grid(axis='y',color='#e2eaef')
 if zero:a.axhline(0,c='#566e7a',lw=.9,ls='--')
def point(a,x,y,e,k,c,m,lab=None):
 a.errorbar(x,y,yerr=e,fmt=m,ms=6,capsize=3,c=c,lw=1.6,label=lab,mfc='white' if k else c,mew=1.3)
m=read('model_summary').query("metric=='effect' and sec==48 and center=='own'").set_index(['link','model','span','hz'])
h=read('human_summary').query("metric=='adj' and method=='local' and rep==2").set_index(['source','span','band'])
names=['Isotropic','MyoGen'];hc=[colors[2],'#7d549c']
f,aa=plt.subplots(2,2,figsize=(9.8,7),layout='constrained')
for j,link in enumerate(['EEG','pair']):
 a=aa[0,j];panel(a,['a   Noisy sinusoid and EMG','b   Ipsilateral EMG pair'][j],'Spatial contrast' if j==0 else '')
 for i,mod in enumerate(['fdi','myo']):
  for k,w in enumerate([8,16]):
   for l,hz in enumerate([10,20,40]):
    r=m.loc[link,mod,w,hz]
    point(a,l-.195+.13*(i*2+k),r.D_mean,r.D_hi-r.D_mean,k,colors[i],'os'[k],names[i]+f', {w} mm' if l==0 else None)
 a.set(xticks=range(3),xticklabels=['10 Hz','20 Hz','40 Hz'],ylim=(-.025,.55),xlim=(-.48,2.48))
 if j==0:a.legend(fontsize=9,ncol=2,loc='upper left',columnspacing=.7,handletextpad=.2)
for j,w in enumerate([8,16]):
 a=aa[1,j];panel(a,'cd'[j]+f'   Noisy sinusoid and EMG, 20 Hz, {w} mm','Spatial contrast' if j==0 else '')
 z=read('cross_summary')
 for i,mod in enumerate(['fdi','myo']):
  for k,site in enumerate(['own','fdi','myo','nominal']):
   r=z.query('sec==48 and span==@w and model==@mod and center==@site').iloc[0]
   a.plot(k-.09+.18*i,r['mean'],marker='oD'[i],ls='',ms=7,c=colors[i],label=names[i] if k==0 else None)
 a.set(xticks=range(4),xticklabels=['Separate','Isotropic','MyoGen','Midpoint'],ylim=(0,.34),xlim=(-.45,3.45),xlabel='Source of center estimate')
 a.legend(ncol=2,loc='lower center',fontsize=9)
f.supxlabel('Response at each position = coherence with the tone minus coherence with the tone removed from the target',fontsize=10,color=ink)
save(f,'FigS11')
if (S/'people.csv').is_file():
 p=read('people').query("metric=='adj' and method=='local' and rep==2 and band=='beta'")
 f,aa=plt.subplots(2,2,figsize=(9.8,7.35),layout='constrained')
 for i,b in enumerate(['FDI','TA']):
  for j,w in enumerate([8,16]):
   a=aa[i,j];panel(a,'abcd'[2*i+j]+'   '+['FDI with CST, 6 s','TA with EEG, 48 s'][i]+f', {w} mm','Coherence difference' if j==0 else '')
   v=p[(p.source==b)&(p.span==w)][['cG','fG']].values
   a.plot([0,1],v.T,'o-',ms=4,color=hc[i],lw=1,alpha=.5)
   if i==0:
    flip=(v[:,0]<0)&(v[:,1]>0)
    assert flip.sum()==1
    a.plot([0,1],v[flip].T,'s--',lw=1.7,color='#bd4f1b',ms=5)
   a.plot([0,1],v.mean(0),'D-',lw=2.8,color=hc[i],ms=7)
   a.set(xticks=[0,1],xticklabels=['Center','Mean at ±8 mm'],ylim=[(-.084,.122),(-.012,.023)][i],xlim=(-.21,1.21))
   a.text(.04,.935,f'Mean change {np.diff(v.mean(0))[0]:+.4f}',transform=a.transAxes,va='top',color=hc[i],weight='bold')
 save(f,'Fig6')
 f,aa=plt.subplots(2,2,figsize=(9.8,7.1),layout='constrained')
 for j,b in enumerate(['FDI','TA']):
  a=aa[0,j];panel(a,['a   First dorsal interosseous, CST','b   Tibialis anterior, EEG'][j],'Spatial contrast' if not j else '')
  for k,w in enumerate([8,16]):
   for l,freq in enumerate(['10','20','40','beta']):
    r=h.loc[b,w,freq]
    point(a,l-.09+.18*k,r.D_mean,r.D_hi-r.D_mean,k,hc[j],'os'[k],f'{w} mm' if l==0 else None)
  a.set(xticks=range(4),xticklabels=['9 to 11','19 to 21','39 to 41','15 to 30'],xlabel='Frequency band (Hz)',xlim=(-.48,3.48))
  a.legend(loc='upper right' if j else 'lower right',fontsize=9)
  a=aa[1,j];w=[8,16][j];panel(a,'cd'[j]+f'   First dorsal interosseous, {w} mm','Beta spatial contrast' if not j else '')
  t=read('matched');d=t[t.span==w].pivot(index='subject',columns='rep',values='D')
  for u,row in enumerate(d.values):a.plot([u-.105,u+.105],row,c='#929faa',lw=1.3)
  for k in range(2):a.scatter(np.arange(9)-.105+.21*k,d[k+1],s=32,marker='oD'[k],color=colors[k],label=f'Plateau {k+1}',zorder=4)
  a.set(xticks=range(9),xticklabels=range(1,10),xlabel='Participant',ylim=(-.036,.098))
  a.legend(loc='upper left',ncol=2,fontsize=9)
 save(f,'FigS4')
 f,aa=plt.subplots(2,3,figsize=(10.3,6.6),layout='constrained')
 z=pd.concat([read('joint_model'),read('joint')]).query('sec!=108')
 for j,model in enumerate(['fdi','myo','human']):
  for i,w in enumerate([8,16]):
   a=aa[i,j];panel(a,'abcdef'[3*i+j]+'   '+['Isotropic','MyoGen','Human FDI'][j]+f', {w} mm','Spatial contrast' if not j else '')
   u=z[(z.model==model)&(z.span==w)]
   a.scatter(u.Ad,u.D,c=colors[j],s=36,alpha=.85,edgecolor='white',lw=.5,zorder=3)
   a.set_ylim([(-.115,.49),(-.115,.49),(-.035,.098)][j]);a.set_xlim([(-.08,.44),(-.08,.44),(-.05,.205)][j])
   a.text(.035,.907,'ρ = %.2f'%u.Ad.corr(u.D,method='spearman'),transform=a.transAxes,fontweight='bold')
   if i:a.set_xlabel('Change in alignment')
 save(f,'FigS5')
f,aa=plt.subplots(1,3,figsize=(10.4,4.5),layout='constrained',sharey=True)
z=read('pinch_summary').set_index(['pair','measure','band','metric'])
for j,(pair,ref) in enumerate([('FDI-APB','EEG'),('FDI-APB','pair'),('FDI-FDS','pair')]):
 a=aa[j];panel(a,['a   EEG and FDI','b   FDI and APB','c   FDI and FDS'][j],'Coherence difference' if not j else '')
 for l,b in enumerate(['10','20','40','beta']):
  for k,metric in enumerate(['avg','imag']):
   r=z.loc[pair,ref,b,metric]
   point(a,l-.087+.174*k,r['mean'],r.hi-r['mean'],k,colors[2-k],'os'[k],['Magnitude squared','Imaginary part squared'][k] if l==0 else None)
 a.set(xticks=range(4),xticklabels=['9 to 11','19 to 21','39 to 41','15 to 30'],xlim=(-.5,3.5),xlabel='Frequency band (Hz)',ylim=(-.035,.085))
 a.tick_params(axis='x',labelsize=8.7)
 if not j:a.legend(loc='upper left',fontsize=9)
save(f,'FigS6')

# First show what one shared pair measures, then the virtual manipulation.
f,aa=plt.subplots(2,2,figsize=(9.6,6.9),layout='constrained')
a=aa[0,0]
a.set_title('a   One pair for the whole muscle',loc='left',pad=10)
a.set(xlim=(-14,25),ylim=(-.1,2.65),xticks=[-8,0,4,8,12,16,20],yticks=[],xlabel='Longitudinal coordinate (mm)')
for k in ['left','top','right']:a.spines[k].set_visible(False)
a.axvline(0,color='#8d9ca9',ls='--',lw=1.2)
a.text(0,2.42,'Mean endplate position',ha='center',fontsize=9)
for y,x in [(1.8,0),(.55,12)]:
 a.plot([x-8,x+8],[y]*2,'o-',color=ink,lw=1.6,ms=10)
 a.scatter(x,y,c=colors[1],marker='|',s=150,lw=2.6,zorder=5)
 a.text(x,y+.18,'16 mm',ha='center',fontsize=9)
a.annotate('',xy=(12,1.15),xytext=(0,1.15),arrowprops=dict(arrowstyle='<->',color=colors[1],lw=1.6))
a.text(6,1.27,'12 mm shift',ha='center',color=colors[1],fontsize=9)
a=aa[0,1];panel(a,'b   Coherence with simulated motor cortex','Interference minus rectified')
u=read('p22_curves').query("arm=='all' and model=='original'").sort_values('mm')
assert list(u.mm)==[0,4,8,12]
a.errorbar(u.mm,u.G,yerr=[u.G-u.G_lo,u.G_hi-u.G],fmt='o-',color=colors[2],capsize=4,lw=2.2)
a.set(xticks=u.mm,xlim=(-1,13),ylim=(-.069,.17),xlabel='Absolute midpoint offset (mm)')
a.text(.04,.9,'Interference higher',color=colors[2],transform=a.transAxes,fontsize=9)
a.text(.57,.08,'Rectified higher',color=ink,transform=a.transAxes,fontsize=9)
v=read('sides').set_index('metric')
for j,metrics in enumerate([['I','R'],['align','cancel']]):
 a=aa[1,j]
 panel(a,['c   Virtual pairs per motor unit','d   Virtual pairs per motor unit'][j],['Beta coherence','Percentage'][j],False)
 for k,key in enumerate(metrics):
  y=v.loc[key,['center','far']].to_numpy(float)*(100 if j else 1)
  a.plot([0,1],y,marker='os'[k],c=colors[k],lw=2,ms=7,label=[['Interference','Rectified'],['Alignment','Cancellation']][j][k])
 a.set(xticks=[0,1],xticklabels=['Same side','Half on each side'],xlim=(-.17,1.17),ylim=[(0,.3),(-4,108)][j])
 a.legend(loc=['upper right','lower left'][j],fontsize=9,facecolor='white',frameon=True,edgecolor='none',framealpha=.95)
save(f,'Fig4')
f,aa=plt.subplots(2,2,figsize=(9.9,7.25),layout='constrained')
t=read('summary').query("window=='central' and arm=='all' and level=='B1' and dist==-1").sort_values('sec')
g=read('p22_long_gate').query("condition=='B1'")
def trace(ax,frame,key,label,c,marker,scale):
 x=np.arange(len(frame))
 ax.fill_between(x,frame[key+'_lo'].values*scale,frame[key+'_hi'].values*scale,alpha=.14,color=c,lw=0)
 ax.plot(x,frame[key].values*scale,marker=marker,ms=5,lw=1.7,label=label,c=c)
 ax.set(xticks=x,xticklabels=frame.sec.astype(int),xlabel='Duration (s)')
a=aa[0,0];panel(a,'a   Same ranking on repetition','Conditional repeatability (%)',False)
assert len(t)==8 and round(100*t.rr.iloc[-1],1)==90.3
for j,key in enumerate(['ii','rr']):trace(a,t,key,['Interference initially higher','Rectified initially higher'][j],colors[j],markers[j],100)
a.set(ylim=(0,105));a.legend(loc='lower right',fontsize=9)
a=aa[0,1];panel(a,'b   Where rankings changed at 300 s','Pairs changing rank (%)',False)
# Supplementary Table 1 in the supplement. Exact numerators and denominators.
counts=read('rank_counts');n=counts.changes.to_numpy();den=counts.pairs.to_numpy()
a.bar(range(4),100*n/den,color=colors[2],width=.56)
for j in range(4):a.text(j,100*n[j]/den[j]+.46,f'{n[j]}/{den[j]}',ha='center',fontsize=9)
a.set(xticks=range(4),xticklabels=[0,4,8,12],ylim=(0,16),xlabel='Absolute midpoint offset (mm)')
for j,dist in enumerate(['all','off']):
 a=aa[1,j];panel(a,['c   Selection including the center','d   Selection excluding the center'][j],'Gain over interference (×10⁻³)' if not j else '')
 for k,mod in enumerate(mods):
  z=g[(g.distance==dist)&(g.model==mod)].sort_values('sec')
  assert len(z)==9
  trace(a,z,'gainI',labels[k],colors[k],markers[k],1000)
aa[1,1].sharey(aa[1,0])
f.legend(*aa[1,0].get_legend_handles_labels(),ncol=3,loc='outside lower center',fontsize=10)
save(f,'FigS12')
