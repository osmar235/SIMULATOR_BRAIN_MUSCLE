"""Aggregate human plots, archived synthetic realizations only. Run from the source bundle."""
from pathlib import Path
import os
P=Path(__file__).resolve().parent
for n in ['figures','cache','preview']:(P/n).mkdir(exist_ok=True)
os.environ.update(MPLCONFIGDIR=str(P/'cache'),MPLBACKEND='Agg')
import numpy as np,pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from PIL import Image
ink='#17354D';muted='#455E71';grid='#DFE7EB';green='#00766B';violet='#734C96';blue='#2063A0';rust='#BD501B'
mpl.rcParams.update({'font.size':8.3,'font.family':'DejaVu Sans','pdf.fonttype':42,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#A6B9C5','xtick.color':muted,'ytick.color':muted,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'xtick.major.size':2.5,'ytick.major.size':0,'axes.titleweight':'bold','axes.titlecolor':ink,'legend.frameon':False,'axes.axisbelow':True,'axes.titlelocation':'left','axes.titlesize':9.5,'axes.titlepad':11,'xtick.labelsize':7.6,'ytick.labelsize':7.6})
def read(n):return pd.read_csv(P/f'data/{n}.csv')
def render(f,id):
 for ext in ['pdf','png']:f.savefig(P/f'figures/{id}.{ext}',dpi=360,facecolor='white')
 plt.close(f)
 with Image.open(P/f'figures/{id}.png') as im:
  im.thumbnail((1360,1170),Image.Resampling.LANCZOS)
  im.save(P/f'preview/{id}.png')
def txt(x,y,t,size=8.5,c=ink,w='normal',ha='left'):
 return f.text(x,y,t,fontsize=size,color=c,weight=w,ha=ha,va='center')
def line(x,y,x2,y2,c=grid,lw=.7):
 f.add_artist(Line2D([x,x2],[y,y2],transform=f.transFigure,color=c,lw=lw))
def label(a,tag,title):
 a.set_title(tag+'   '+title,loc='left',fontweight='bold',pad=11)
def fmt(v,k=4):return f'{v:.{k}f}'.replace('-','−')
def ci(ax,x,y,l,h,c,m='o',size=5.3):
 ax.errorbar(x,y,xerr=[[x-l],[h-x]],fmt=m,markersize=size,color=c,elinewidth=1.5,capsize=3,mew=1.1,zorder=3)
def gridx(ax):
 ax.grid(axis='x',color=grid,lw=.65)
 ax.axvline(0,ls=(0,(3,2.5)),lw=.9,c='#78909D',zorder=1)
six=read('Fig6').set_index(['source','span'])
f=plt.figure(figsize=(7.28,4.92))
txt(.02,.956,'Beta coherence at central and outer electrode positions',11.3,ink,'bold')
txt(.02,.896,'G = interference minus rectified coherence after time-shift correction, 15–30 Hz',8.6,muted)
line(.02,.85,.98,.85)
txt(.02,.788,'Spacing',8.4,ink,'bold')
for x,t in [(.164,'Center'),(.262,'Outer')]:txt(x,.788,t,8.4,ink,'bold','center')
txt(.478,.788,'Outer minus center',8.4,ink,'bold','center')
txt(.684,.788,'Change',8.4,ink,'bold','center')
txt(.804,.795,'Positive',8.3,ink,'bold','center');txt(.804,.758,'change',8.3,ink,'bold','center')
txt(.926,.795,'Predicted',8.2,ink,'bold','center');txt(.926,.758,'reversal',8.2,ink,'bold','center')
for j,(key,full,c) in enumerate([('FDI','First dorsal interosseous   ·   CST and EMG   ·   6 s   ·   n = 9',green),('TA','Tibialis anterior   ·   EEG and EMG   ·   48 s   ·   n = 4',violet)]):
 y=.683-j*.299
 f.add_artist(Rectangle((.019,y-.035),.959,.07,transform=f.transFigure,fc=['#E7F4F1','#F3EFF8'][j],ec='none',zorder=-1))
 txt(.031,y,full,8.9,c,'bold')
 a=f.add_axes([.331,y-.229,.294,.18])
 a.set(xlim=(-.018,.052),ylim=(-.50,1.5),xticks=[-.01,0,.01,.02,.03,.04,.05],yticks=[])
 gridx(a)
 a.set_xticklabels(['−0.01','0','','0.02','','0.04',''])
 if j==0:
  a.tick_params(axis='x',bottom=False,labelbottom=False)
  a.spines['bottom'].set_visible(False)
 for k,span in enumerate([8,16]):
  q=six.loc[key,span]
  ypos=y-.094-.09*k
  ci(a,q.D_mean,1-k,q.D_lo,q.D_hi,c,['o','s'][k])
  txt(.026,ypos,'abcd'[2*j+k],9.6,c,'bold');txt(.063,ypos,f'{span} mm',8.4)
  for x,value in zip([.164,.262],[q.cG_mean,q.fG_mean]):txt(x,ypos,fmt(value),8.6,ink,'normal','center')
  txt(.684,ypos,('+' if q.D_mean>0 else '')+fmt(q.D_mean),8.7,c,'bold','center')
  txt(.804,ypos,f'{int(q.D_pos)} of {int(q.D_n)}',8.6,ink,'normal','center')
  txt(.926,ypos,f'{int(q.flip)} of {int(q.D_n)}',8.6,ink,'normal','center')
line(.02,.084,.98,.084)
txt(.02,.041,'Points show mean paired changes. Bars show descriptive 95% t intervals across participants.',8,muted)
render(f,'Fig6')
# S4
f=plt.figure(figsize=(7.3,5.8))
t=read('FigS4')
for j,(key,lab) in enumerate([('FDI','FDI with CST   ·   n = 9'),('TA','Tibialis anterior with EEG   ·   n = 4')]):
 a=f.add_axes([.101+.495*j,.596,.375,.293])
 label(a,'ab'[j],lab)
 a.set(ylim=(-.5,3.5),yticks=range(4),yticklabels=['15–30','39–41','19–21','9–11'],xlabel='Spatial contrast')
 a.set_xlim([(-.060,.116),(-.031,.031)][j])
 a.set_xticks([[-.05,0,.05,.10],[-.03,-.015,0,.015,.03]][j])
 a.set_xticklabels([['−.05','0','.05','.10'],['−.030','−.015','0','.015','.030']][j])
 a.set_ylabel('Band (Hz)',labelpad=4)
 a.axhspan(-.47,.47,color='#EFF4F6',zorder=-2)
 gridx(a)
 for y,band in enumerate(['beta','40','20','10']):
  for k,span in enumerate([8,16]):
   z=t.query("method=='local' and source==@key and band==@band and span==@span").iloc[0]
   ci(a,z.D_mean,y+.12-.24*k,z.D_lo,z.D_hi,[blue,rust][k],'os'[k],4.5)
for k,span in enumerate([8,16]):
 x=.679+.161*k
 f.add_artist(Line2D([x],[.97],marker='os'[k],color=[blue,rust][k],transform=f.transFigure,ms=5))
 txt(x+.018,.97,f'{span} mm',8.5)
line(.021,.477,.98,.477)
txt(.022,.441,'FDI at 70 matched sites across two plateaus',9.6,ink,'bold')
txt(.978,.441,'15–30 Hz   ·   9 participants',8.3,muted,ha='right')
for j,span in enumerate([8,16]):
 a=f.add_axes([.14+.481*j,.17,.319,.154])
 label(a,'cd'[j],f'{span} mm spacing')
 z=t.query("method=='repeat' and span==@span").sort_values('rep')
 a.set(ylim=(-.5,1.5),xlim=(-.016,.052),yticks=[1,0],yticklabels=['Plateau 1','Plateau 2'],xticks=[-.01,0,.01,.02,.03,.04,.05])
 a.set_xticklabels(['−.01','0','.01','.02','.03','.04','.05'])
 gridx(a)
 for k,q in enumerate(z.itertuples()):
  ci(a,q.D_mean,1-k,q.D_lo,q.D_hi,[blue,rust][j],'os'[j])
 txt(.30+.48*j,.087,'Between plateaus   ρ = '+fmt(z.rho.iloc[0],2),8.5,ink,'bold','center')
txt(.5,.029,'Outer minus central G   ·   Mean and descriptive 95% t interval   ·   ρ denotes Spearman correlation',7.8,muted,ha='center')
render(f,'FigS4')
# S5
data5=read('FigS5')
s=data5.loc[data5.block=='summary'].copy();sim=data5.loc[data5.block=='synthetic'].copy()
f=plt.figure(figsize=(7.36,5.03))
txt(.02,.955,'Alignment and coherence across electrode positions',11,ink,'bold')
txt(.02,.898,'Simulated realizations',8.6,muted,'bold')
txt(.631,.898,'Rank correlations',8.6,muted,'bold')
line(.02,.862,.58,.862);line(.63,.862,.98,.862)
for j,w in enumerate([8,16]):
 y=.548-.384*j
 for k,m in enumerate(['fdi','myo']):
  a=f.add_axes([.085+.277*k,y,.213,.224])
  label(a,'abde'[2*j+k],['Isotropic','MyoGen'][k]+f', {w} mm')
  u=sim.query('model==@m and span==@w')
  assert len(u)==48
  a.scatter(u.Ad,u.D,c=[blue,rust][k],s=15,alpha=.84,edgecolors='white',lw=.34)
  a.set(xlim=(-.08,.44),ylim=(-.115,.49),xticks=[0,.2,.4],yticks=[-.1,0,.1,.2,.3,.4])
  a.grid(color=grid,linewidth=.5)
  a.axhline(0,lw=.7,c='#849AA7')
  if k==0:a.set_ylabel('Spatial contrast')
  if j:a.set_xlabel('Change in alignment')
 a=f.add_axes([.751,y,.167,.224])
 a.text(-.72,1.20,'cf'[j]+f'   Models and FDI, {w} mm',size=9.35,weight='bold',transform=a.transAxes,va='center')
 a.set(ylim=(-.5,2.5),yticks=[2,1,0],yticklabels=['Isotropic','MyoGen','Human FDI'],xticks=[-.5,0,.5,1],xlim=(-.55,1.04))
 a.set_xticklabels(['−0.5','0','0.5','1'])
 gridx(a)
 for k,m in enumerate(['fdi','myo','human']):
  z=s.query('model==@m and span==@w').iloc[0]
  color=[blue,rust,green][k]
  ci(a,z.rho,2-k,z.rmin,z.rmax,color,'osD'[k],4.6)
  a.text(1.08,2-k,fmt(z.rho,2),ha='left',va='center',transform=a.get_yaxis_transform(),color=color,weight='bold',fontsize=8.2)
 if j:a.set_xlabel('Spearman ρ')
txt(.022,.032,'Each model has 48 realizations. Human FDI has 9 participants. Bars show leave-one-out ranges.',7.9,muted)
render(f,'FigS5')
import fig13
