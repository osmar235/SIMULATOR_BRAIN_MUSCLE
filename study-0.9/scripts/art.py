"""Vector anatomy and paths, plotted together with the archived numerical traces."""
from pathlib import Path
import os
P=Path(__file__).resolve().parents[1]
F=P/'figures';I=P/'inputs'; W=P/'review'
os.environ['MPLCONFIGDIR']=str(P/'cache')
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.path import Path as Path2
from matplotlib.patches import PathPatch,Ellipse,Rectangle,FancyBboxPatch,Polygon
from matplotlib.collections import LineCollection
import numpy as np,pandas as pd
from PIL import Image
ink='#152F45';slate='#50657A';pale='#D5E1E7';blue='#1D62A4';sky='#E9F3FC';teal='#007C70';mint='#E0F3EE';rust='#BE5133';gold='#B56B16';mauve='#794C90';smoke='#F3F6F8'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'text.color':ink,'pdf.fonttype':42,'svg.fonttype':'none','axes.labelcolor':ink,'axes.edgecolor':pale,'xtick.color':slate,'ytick.color':slate,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'xtick.major.size':0,'ytick.major.size':0,'axes.titleweight':'bold','axes.titlecolor':ink,'path.simplify':False})
D=np.load(I/'traces.npz')
def canvas(h):
 global a,f,H
 H=h;f=plt.figure(figsize=(7.6,h/100));a=f.add_axes([0,0,1,1]);a.set_xlim(0,760);a.set_ylim(h,0);a.axis('off')
def save(i):
 for ext in ('pdf','png'):
  f.savefig(F/f'Fig{i}.{ext}',dpi=400,facecolor='white')
 f.savefig(W/f'Fig{i}.svg')
 im=Image.open(F/f'Fig{i}.png');im.thumbnail((1024,1100));im.save(W/f'Fig{i}.png');plt.close(f)
def txt(x,y,s,size=9,c=ink,b=False,ha='left',**kw):
 a.text(x,y,s,fontsize=size,color=c,fontweight='bold' if b else 'normal',ha=ha,va='center',zorder=12,**kw)
def title(x,y,letter,s):
 txt(x,y,letter,13,ink,1);txt(x+25,y,s,11,ink,1)
def box(x,y,w,h,c,ed='none',rad=5,lw=.7,z=0):
 a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle=f'round,pad=0,rounding_size={rad}',facecolor=c,edgecolor=ed,lw=lw,zorder=z))
def el(x,y,w,h,c,e='none',l=.7,z=3,ang=0):
 a.add_patch(Ellipse((x,y),w,h,angle=ang,facecolor=c,edgecolor=e,lw=l,zorder=z))
def path(v,col=ink,w=1,fc='none',z=2,ls='-'):
 pts=np.reshape(v,(-1,2))
 assert (len(pts)-1)%3==0
 a.add_patch(PathPatch(Path2(pts,[1]+[4]*(len(pts)-1)),lw=w,facecolor=fc,edgecolor=col,capstyle='round',joinstyle='round',zorder=z,linestyle=ls))
def line(x,y,xx,yy,c=pale,w=.75,z=1,ls='-'):
 a.plot([x,xx],[y,yy],lw=w,color=c,solid_capstyle='round',zorder=z,ls=ls)
def arrow(x,y,xx,yy,c=ink,w=1,ms=9):
 a.annotate('',xy=(xx,yy),xytext=(x,y),arrowprops=dict(arrowstyle='-|>',lw=w,color=c,shrinkA=0,shrinkB=0,mutation_scale=ms),zorder=8)
def wave(x,y,w,h,z,c,zero=False,scale=None,lw=.72):
 z=np.array(z)
 if not zero:z=z-z.mean()
 m=np.max(np.abs(z)) if scale==None else scale
 u=np.arange(len(z))*w/len(z)+x
 line(x,y,x+w,y,pale,.48)
 a.plot(u,y-h*z/m,lw=lw,c=c,solid_joinstyle='round',zorder=6)
def neuron(x,y,r,col=teal):
 for theta in np.deg2rad([185,220,256,304,340,22,143]):
  p=np.array([x,y]);d=np.array([np.cos(theta),np.sin(theta)])*r
  path(np.r_[p,p+.4*d,p+1.1*d,p+1.8*d],col,1.2,z=5)
  for ang in [-.45,.45]:
   u=np.array([np.cos(theta+ang),np.sin(theta+ang)])*r*.84
   path(np.r_[p+1.33*d,p+1.58*d,p+1.58*d+.74*u,p+1.68*d+u],col,.71,z=5)
 el(x,y,1.95*r,1.76*r,col,z=6);el(x-.11*r,y-.08*r,.84*r,.84*r,'#f7faf9',z=6);el(x,y,.38*r,.38*r,col,z=7)
def anatomy():
 # Lateral schematic. The skull surface, folds, cerebellum and descending projections use separate paths.
 path([120,304,124,268,125,253,111,244,97,246,72,255,64,244,60,238,65,229,60,225,55,223,55,220,60,216,54,215,51,212,56,204,57,199,36,204,40,193,48,181,60,165,57,159,45,142,63,97,86,78,116,47,169,45,212,58,280,79,306,161,260,214,236,243,226,255,245,302], '#9AAEBB',1.1,'#F3F6F7')
 path([56,159,65,152,75,152,84,157,74,157,72,165,62,163],slate,.8)
 path([62,168,68,170,69,169,76,164],slate,.65)
 path([142,202,131,179,171,170,165,202,163,214,150,234,146,215,145,209,150,204,155,204],'#aabac4',1)
 path([182,174,201,174,220,200,207,227,192,256,200,275,196,307,182,314,165,311,167,296,168,267,177,245,165,228,150,221,157,210,165,199,162,186,163,179,182,174], '#AE8059',1,'#F2D8AB',z=2)
 path([208,169,237,154,271,178,259,201,248,226,203,239,192,216,181,194,196,190,208,169],'#90A5B3',1,'#DCE5EB',z=3)
 for k in range(8):
  y=182+k*5.4
  path([196,y,213,y-9,235,y-6,258-k*1.8,y-6],'#96B0BF',.65,z=4)
 contour=[73,153,62,136,72,118,82,112,81,96,94,86,109,85,113,69,130,67,143,67,155,58,173,62,183,67,203,58,221,76,228,83,244,83,259,103,258,117,275,126,279,149,269,162,267,177,245,180,234,175,218,180,197,164,180,175,161,179,160,196,138,195,115,203,103,184,107,174,90,175,74,169,73,153]
 path(contour,'#57758B',1.35,'#D4E5EE',z=4)
 folds=[
 [83,112,96,100,110,109,114,118,118,133,98,137,104,150],
 [109,85,119,92,116,103,130,103,147,104,130,119,143,128],
 [72,145,80,131,86,148,94,135,103,119,91,122,90,117],
 [77,158,92,162,104,152,116,158,127,159,129,149,143,149,165,150,175,132,189,128],
 [144,67,152,82,138,88,143,99,152,106,152,112,154,124],
 [182,67,195,80,172,93,184,106,186,116,173,126,166,128],
 [208,73,214,89,196,96,199,109,208,126,187,134,183,142],
 [232,89,212,95,228,106,217,118,218,133,205,125,197,145],
 [252,106,234,106,245,120,232,128,217,133,224,143,215,148],
 [268,139,252,133,248,148,233,143],
 [107,173,122,169,133,163,151,164,170,168,185,146,201,150,217,157,231,152,235,166],
 [117,184,125,174,141,191,156,175],
 [268,159,252,154,250,172,238,159],
 [118,135,130,135,133,142,128,148]]
 for v in folds:
  path((np.reshape(v,(-1,2))+[1,2]).ravel(),'#F6FAFC',2.6,z=5)
  path(v,'#7898AF',1.18,z=5)
 path([162,64,174,62,182,74,173,87,159,102,179,105,163,122,158,127,151,123,157,113,163,104,147,95,157,84,162,79,154,72,162,64],blue,1.3,'#4F96CB',6)
 # Tract
 path([160,117,156,149,191,191,184,235,179,259,178,286,177,312],'white',4.8,z=6)
 path([160,117,156,149,191,191,184,235,179,259,178,286,177,312],blue,2.35,z=7)
 el(173,219,20,33,'#f0ac79',rust,1,7,-18)
 for dx,dy in [(-3,-8),(1,-2),(-2,5),(4,8)]:el(173+dx,219+dy,4,4,rust,z=8)
 path([173,218,198,238,186,282,188,313],rust,2.1,z=8)
 arrow(177,306,180,318,blue,1.7,10);arrow(188,306,185,318,rust,1.7,10)
 for x,y,k in [(98,61,-28),(130,48,-15),(164,44,1),(198,49,14),(231,64,29)]:
  el(x,y,22,10,ink if x==164 else '#acbcc7','white',.8,7,k);el(x,y-2,13,5,blue if x==164 else '#D7E3E9',z=8,ang=k)
 line(163,64,164,49,blue,1.6,8,':')
 line(168,45,235,35,blue,.8,8);txt(241,35,'C3',9.2,blue,1)
 line(164,91,122,56,blue,.8,8);line(122,56,50,56,blue,.8,8);txt(16,55,'M1',9.3,blue,1)
 line(177,223,246,238,rust,.8,8);txt(249,240,'PMRF',9.2,rust,1)
 txt(25,283,'Descending',8.5,slate);txt(25,298,'projections',8.5,slate)
 line(98,293,170,293,slate,.7,8)
 # Spinal cross-section
 path([180,343,120,299,57,352,101,393,122,411,163,402,180,391,204,409,248,404,263,381,276,348,240,308,180,343],'#819EAF',1.1,'#E4EEF2',1)
 path([180,360,164,361,159,337,142,341,135,347,157,362,143,368,116,368,116,393,140,390,164,389,166,373,180,374,200,373,207,393,227,388,251,383,230,366,215,367,203,358,227,340,217,339,206,334,196,361,180,360],'#A3B9C6',.8,'#B7CDDA')
 el(180,367,7,6,'white',slate,.8,5)
 el(182,327,19,19,ink,'white',.85,8);txt(182,326,'+',11,'white',1,'center')
 txt(213,313,'Shared input',8.5,ink,1)
 path([182,336,183,350,208,335,221,353],ink,1.55,z=6)
 arrow(221,353,207,371,ink,1.2);arrow(221,353,238,371,ink,1.2)
 neuron(206,379,6,teal);neuron(238,379,6,mauve)
 txt(10,346,'Two pools',8.4,ink,1);txt(10,362,'Same side',8.4,slate)
 line(70,372,142,394,slate,.6,6);line(142,394,199,387,slate,.6,6)
 for x,d,c in [(206,-1,teal),(238,1,mauve)]:
  for n in [-1,0,1]:
   end=95 if d<0 else 262
   path([x,386,x+7*n,415,end+8*n,399,end+10*n,441],c,1.2 if not n else .67,z=4)
def muscle(x,y,c,lab):
 # Two separate observations of agonist-like pools.
 e='#9D4C47';fc='#EBB3A3'
 path([x-6,y-49,x-9,y-22,x-51,y-13,x-48,y+54,x-46,y+101,x-11,y+127,x-7,y+161,x-2,y+169,x+4,y+167,x+8,y+160,x+10,y+129,x+47,y+95,x+47,y+45,x+50,y-8,x+11,y-24,x+7,y-49,x+1,y-52,x-2,y-52,x-6,y-49],e,.8,fc,2)
 for j in range(-7,8):
  path([x+j*.75,y-43,x+j*8.2,y+11,x+j*8.4,y+72,x+j*.9,y+157],['#FDE6D7','#BB6559','#D58970'][j%3],.85, z=3)
 for n in [-1,0,1]:
  xx=x+10*n
  path([xx,y-31,xx+5,y-14,x-29,y+9,x+n*29,y+45],c,1.3,z=6)
  for j in [-1,1]:
   line(x+n*29,y+45,x+n*29+4*j,y+49,c,1.1,6);el(x+n*29+4*j,y+49,4,4,c,z=7)
 for dy in [17,81]:
  el(x+12,y+dy,27,23,ink,'white',1,7);el(x+12,y+dy,16,12,'#F3F7F8',c,1,8)
  path([x+13,y+dy,x+44,y+dy+2,x+37,y+50,x+61,y+50],c,1.35,z=9)
 txt(x,y+186,lab,9.3,c,1,'center')
def first():
 canvas(692)
 title(8,14,'a','Neural and recording pathways');title(352,14,'b','Signals from the same realization')
 anatomy()
 muscle(95,472,teal,'Muscle A');muscle(262,472,mauve,'Muscle B')
 line(336,34,336,667,pale,.9)
 for t in range(5):line(360+95*t,60,360+95*t,605,'#E6ECEF',.52)
 for k,(lab,key,col) in enumerate([('Scalp EEG at C3','EEG',blue),('Cortical current projected to C3','source',blue),('M1 projection to the motor pool','M1',blue),('PMRF projection to the motor pool','PMRF',rust),('Discharges in pool A','spikes',ink),('Interference EMG of muscle A','A',teal),('Interference EMG of muscle B','B',mauve)]):
  y=50+80*k
  txt(359,y,lab,9,col,1)
  if k==4:
   rows,ts=np.where(D[key][:,::1][:,:5000])
   lines=[[(360+t*380/5000,y+15+v*.7),(360+t*380/5000,y+15.68+v*.7)] for v,t in zip(rows,ts)]
   a.add_collection(LineCollection(lines,lw=.55,colors=ink,alpha=.89))
   txt(744,y+14,'1',7,slate);txt(744,y+64,'72',7,slate)
  else:
   z=D[key][:len(D[key])//2]
   wave(360,y+41,380,25,z,col,lw=.68 if k>=5 else .91)
 line(360,604,740,604,slate,.7)
 for n in range(5):
  x=360+95*n;line(x,604,x,608,slate,.8);txt(x,620,str(n*250),8.3,slate,False,'center')
 txt(550,641,'Time from start of excerpt (ms)',9,ink,False,'center')
 txt(550,666,'Each trace uses its own vertical scale',8,slate,False,'center')
 save(1)
if __name__=='__main__':first()

