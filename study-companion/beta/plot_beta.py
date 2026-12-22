"""Render Supplementary Figures 19 and 20 from stored statistics."""
from pathlib import Path
import os,json
P=Path(__file__).resolve().parent
os.environ['MPLCONFIGDIR']=str(P/'cache')
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import FancyBboxPatch,Rectangle,FancyArrowPatch
from matplotlib.lines import Line2D
import numpy as np,pandas as pd
F=P.parent/'figures';F.mkdir(exist_ok=True)
S=pd.read_csv(P/'summary.csv');D=pd.read_csv(P/'by_seed.csv');W=pd.read_csv(P/'power.csv')
L=json.loads((P/'spectral_group.json').read_text())
order=json.loads((P/'analysis.json').read_text())['seed_order']
navy='#153550';muted='#3D5C71';teal='#007466';blue='#1765AB';rust='#BB481E';purple='#804789';grid='#d9e3e9'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':7.7,'text.color':navy,'axes.labelcolor':navy,'xtick.color':muted,'ytick.color':muted,'axes.edgecolor':'#afc2cc','axes.spines.top':False,'axes.spines.left':False,'axes.spines.right':False,'xtick.major.size':0,'ytick.major.size':0,'xtick.major.pad':2,'ytick.major.pad':2,'pdf.fonttype':42,'axes.linewidth':.65})
pairs=['EEG_EMG','EMG_EMG'];forms=['interference','rectified']
def get(p,r,e,n='fixed',w='original'):
 def pick(t):return t[(t.pair==pairs[p])&(t.representation==forms[r])&(t.noise==n)&(t.weights==w)]
 u=pick(S);z=u[u.effect==e].iloc[0];v=pick(D)
 assert list(v.seed)==order
 return z,1000*v[e].to_numpy()
def text(x,y,s,sz=8,c=navy,b=False,ha='left'):
 f.text(x,y,s,fontsize=sz,color=c,weight='bold' if b else 'normal',va='center',ha=ha)
def rule(y):f.add_artist(Line2D([.012,.988],[y,y],lw=.64,c=grid,transform=f.transFigure))
def box(x,y,w,h,c):
 f.add_artist(FancyBboxPatch((x,y-h/2),w,h,boxstyle='round,pad=0.002,rounding_size=.008',fc=c,ec='none',transform=f.transFigure,zorder=-3))
def arrow(x,y,x1,y1):
 f.add_artist(FancyArrowPatch((x,y),(x1,y1),arrowstyle='-|>',mutation_scale=8,color=muted,lw=.85,transform=f.transFigure))
def panel(y,k,name):
 text(.012,y,k,10,navy,True);text(.052,y,name,9,navy,True)
def ticks(a,axis):
 a.set_axisbelow(True);a.grid(axis=axis,c=grid,lw=.52)
 (a.axvline if axis=='x' else a.axhline)(0,c='#657e8f',linestyle=(0,(3,2)),lw=.75,zorder=1)
def point(a,y,z,c,m='o'):
 a.plot([z.lo*1000,z.hi*1000],[y,y],lw=1.9,c=c,solid_capstyle='round',zorder=4)
 a.scatter(z['mean']*1000,y,c=c,s=19,linewidth=.42,edgecolor='white',marker=m,zorder=5)
def save(name):
 for ext in ('pdf','png'):f.savefig(F/(name+'.'+ext),dpi=340,facecolor='white')
 plt.close(f)
def main():
 global f
 f=plt.figure(figsize=(7.45,6.65))
 panel(.966,'a','Independent changes in beta amplitude')
 text(.985,.966,'108 s     |     30 paired realizations',7.6,muted,False,'right')
 for i,(y,src,ctrl,end,cc,fill) in enumerate([(.896,'Cortical projection','Add EEG background','Scalp EEG',blue,'#e7f1fa'),(.814,'Descending command','Activate both motor pools','EMG A and EMG B',teal,'#dff2ee')]):
  box(.015,y,.245,.055,fill);text(.137,y,src,8,cc,True,'center')
  arrow(.264,y,.302,y);box(.307,y,.155,.055,'#f0f3f6');text(.385,y,'100% or 95%',8,navy,True,'center')
  arrow(.466,y,.505,y);text(.621,y,ctrl,7.85,muted,False,'center')
  arrow(.734,y,.768,y);box(.773,y,.21,.055,fill);text(.878,y,end,8,cc,True,'center')
 rule(.755)
 panel(.72,'b','Same noise before and after the intervention')
 text(.986,.72,'Mean decrease  (× 10⁻³)',7.6,muted,False,'right')
 for j in [0,1]:
  x=.272+j*.37;w=.269;c=[teal,purple][j]
  text(x+w*.5,.666,forms[j].capitalize()+' EMG',8.4,c,True,'center')
  text(x+w+.05,.665,'Mean',7,muted,True,'center')
  a=f.add_axes([x,.434,w,.204]);a.set_xlim(-10,26);a.set_xticks([-10,0,10,20]);a.set_ylim(-.52,3.52);a.set_yticks([]);ticks(a,'x')
  for i,(p,k,title) in enumerate([(0,'motor','Command'),(0,'source','EEG source'),(0,'joint','Both'),(1,'joint','Both')]):
   y=3-i;v=.434+(y+.52)*.204/4.04
   if not j:
    text(.012,v,['EEG-EMG','EMG-EMG'][p],7.35,navy,True)
    text(.132,v,title,7.5,muted)
   z,t=get(p,j,k)
   a.scatter(t,y+.167*np.sin(np.arange(30)*2.4),c=c,alpha=.31,s=7.7,lw=0)
   point(a,y,z,c)
   text(x+w+.079,v,f"{z['mean']*1000:.2f}",7.8,c,True,'right')
 rule(.38)
 panel(.344,'c','Independent noise in the reference recording')
 text(.986,.344,'Decrease in coherence  (× 10⁻³)',7.6,muted,False,'right')
 for j,(p,r) in enumerate([(0,0),(1,0),(0,1),(1,1)]):
  x=.065+.237*j;w=.202;c=[teal,purple][r]
  text(x+w/2,.292,['EEG-EMG','EMG-EMG'][p],8.3,navy,True,'center')
  text(x+w/2,.255,['Interference','Rectified'][r],7.7,c,True,'center')
  a=f.add_axes([x,.105,w,.127]);a.set_xlim(-.22,1.22);a.set_ylim(-45,52);ticks(a,'y')
  a.set_xticks([0,1],['0%','5%']);a.set_yticks([-40,0,40])
  if j:a.tick_params(labelleft=False)
  q,v=get(p,r,'zero','both');z,u=get(p,r,'joint','both')
  for m,n in zip(v,u):a.plot([0,1],[m,n],c=c,marker='o',ms=1.8,alpha=.31,lw=.6,mew=0)
  a.plot([0,1],[v.mean(),u.mean()],c=navy,lw=1.45,marker='D',ms=3.65,zorder=5)
  for i,k in enumerate([q,z]):text(x+w*(i+.22)/1.44,.039,f'{k.down}/30',7.8,c,True,'center')
 save('FigS20')
def supplement():
 global f
 f=plt.figure(figsize=(7.45,6.45))
 panel(.964,'a','Realizations with a decrease in coherence')
 text(.985,.964,'Control → joint attenuation',7.6,muted,False,'right')
 for i in [0,1]:
  x=.415+.377*i
  text(x,.909,['Interference EMG','Rectified EMG'][i],8.4,[teal,purple][i],True,'center')
 text(.018,.855,'Noise replaced',7.6,muted,True)
 for j in range(4):text(.321+.188*j,.855,['EEG-EMG','EMG-EMG'][j%2],7.5,muted,True,'center')
 for i,(n,t) in enumerate(zip(['fixed','private','background','both'],['None','Motor pools','EEG background','Both'])):
  y=.809-i*.052
  if i%2:box(.012,y,.964,.044,'#f0f5f8')
  text(.018,y,t,7.7,navy,i==3)
  for j in range(4):
   a,b=[get(j%2,j//2,e,n)[0] for e in ['zero','joint']]
   text(.321+.188*j,y,f'{a.down}   →   {b.down}',8.1,[teal,purple][j//2],True,'center')
 rule(.605)
 panel(.564,'b','Beta source-to-background ratio')
 panel(.518,'','') if False else None
 text(.185,.518,'EEG before attenuation (dB)',7.55,muted,False,'center')
 ax=f.add_axes([.064,.248,.246,.238]);ax.set_xlim(-.25,1.25);ax.set_ylim(-10.45,-7.6);ax.set_xticks([0,1],['Original','Revised']);ax.set_yticks([-10,-9,-8]);ax.set_axisbelow(True);ax.grid(axis='y',c=grid,lw=.55)
 data=[]
 for j,v in enumerate(['original','revised']):
  a=W[(W.weights==v)&(W.new_background==0)&(W.attenuated==0)]
  assert list(a.seed)==order
  data.append(a.sbr.to_numpy())
 for v in np.array(data).T:ax.plot([0,1],v,color='#7f9aae',alpha=.51,marker='o',mew=0,ms=1.8,lw=.55)
 med=np.median(data,axis=1);ax.plot([0,1],med,c=navy,lw=1.5,marker='D',ms=3.5)
 for j,v in enumerate(med):ax.text(j,v+.17,f'{v:.2f}'.replace('-','−'),ha='center',fontsize=7.6,weight='bold',bbox=dict(fc='white',ec='none',pad=1.1))
 text(.378,.564,'c',10,navy,True);text(.418,.564,'EEG and interference EMG',9,navy,True)
 text(.414,.517,'Joint attenuation',7.35,muted,True);text(.753,.517,'Mean decrease  (× 10⁻³)',7.5,muted,False,'center')
 text(.984,.517,'Count',7.35,muted,True,'right')
 ax=f.add_axes([.593,.248,.306,.238]);ax.set_xlim(-7,10);ax.set_ylim(-.52,3.52);ax.set_yticks([]);ax.set_xticks([-5,0,5,10]);ticks(ax,'x')
 for i,(n,t) in enumerate(zip(['fixed','private','background','both'],['Noise fixed','Motor pools','EEG background','Both replaced'])):
  y=3-i
  text(.414,.248+(y+.52)*.238/4.04,t,7.3,muted)
  for j,k in enumerate(['original','revised']):
   z,_=get(0,0,'joint',n,k);off=[.15,-.15][j];c=[blue,rust][j]
   point(ax,y+off,z,c,['o','s'][j])
   text(.963,.248+(y+off+.52)*.238/4.04,str(z.down),7.25,c,True,'center')
 text(.566,.183,'●  Original weights',7.6,blue,True);text(.792,.183,'■  Revised weights',7.6,rust,True)
 rule(.151)
 panel(.112,'d','Mean squared log spectral error in six participants excluded from fitting')
 for i,(title,k) in enumerate([('Source alone','alone'),('Original weights','original'),('Revised weights','revised')]):
  x=.021+.326*i;text(x,.052,title,7.6,muted);text(x+.283,.052,f'{L[k]:.5f}',8.3,[navy,blue,rust][i],True,'right')
 save('FigS19')
if __name__=='__main__':main();supplement()
