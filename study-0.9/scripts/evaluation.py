from pathlib import Path
import os
P=Path(__file__).resolve().parents[1]
F=P/'figures'
os.environ['MPLCONFIGDIR']=str(P/'cache')
import matplotlib as mpl
mpl.use('Agg')
import numpy as np,pandas as pd
from matplotlib import pyplot as plt
from matplotlib.patches import FancyBboxPatch
from PIL import Image
navy='#17354D';green='#007569';orange='#B34621';blue='#215E9F';light='#E0E8EE';gray='#506477'
mpl.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','pdf.fonttype':42,'text.color':navy,'axes.labelcolor':navy,'axes.edgecolor':light,'xtick.color':gray,'ytick.color':gray,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'xtick.major.size':0,'ytick.major.size':0,'axes.titleweight':'bold','axes.titlecolor':navy})
def save(f,i):
 for e in ['png','pdf']:f.savefig(F/f'Fig{i}.{e}',dpi=320)
 im=Image.open(F/f'Fig{i}.png');im.thumbnail((865,760));im.save(P/f'review/Fig{i}.png');plt.close(f)
e=pd.read_csv(P/'inputs/EEG.csv')
d=pd.read_csv(P/'inputs/discharge.csv')
d=d[d.primary==True]
assert np.allclose(d.relative_joint_reduction,[.2624,.4262,.3317],atol=.00006)
assert round(e.original_EEG_loss.mean(),4)==18.118 and round(e.candidate_EEG_loss.mean(),4)==.5082
f=plt.figure(figsize=(7.5,6.75))
a=f.add_axes([0,.434,1,.566]);a.axis('off');a.set_xlim(0,1);a.set_ylim(0,1)
def box(x,y,w,h,t,sub,c=navy,bg='#EDF3F8'):
 a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.005,rounding_size=.015',facecolor=bg,edgecolor='none'))
 a.text(x+w/2,y+h*.68,t,ha='center',va='center',fontsize=9.3,weight='bold',color=c)
 a.text(x+w/2,y+h*.3,sub,ha='center',va='center',fontsize=8.4,color=c)
def link(x,y,z,u):
 a.annotate('',(z,u),(x,y),arrowprops=dict(arrowstyle='-|>',shrinkA=0,shrinkB=0,lw=1.35,color=gray))
a.text(.015,.94,'a    Descending input and surface recordings',weight='bold',fontsize=11)
box(.018,.61,.244,.199,'Motor cortex (M1)','Excitation and inhibition')
box(.018,.28,.244,.199,'Brainstem (PMRF)','Independent populations')
box(.353,.61,.27,.199,'Cortical current','Two compartments')
box(.71,.61,.27,.199,'Scalp EEG','C3 plus background',green,'#DCF2ED')
box(.353,.28,.27,.199,'Motor neuron pool','72 units with private input')
box(.71,.28,.27,.199,'Surface EMG','Sum of unit potentials',green,'#DCF2ED')
link(.269,.71,.343,.71);link(.631,.71,.70,.71)
link(.269,.38,.343,.38);link(.631,.38,.70,.38)
a.plot([.268,.3,.3],[.661,.661,.44],color=gray,lw=1.35);link(.3,.44,.343,.44)
a.text(.671,.425,'Spikes',ha='center',fontsize=7.6)
a.plot([.845,.845],[.489,.597],ls=':',lw=1.5,color=green)
a.text(.828,.546,'Coherence',ha='right',va='center',color=green,fontsize=8.6)
a.text(.018,.147,'Change the command',weight='bold',color=blue)
a.text(.353,.147,'Hold discharges fixed',weight='bold',color=blue)
a.text(.71,.147,'Change the recording',weight='bold',color=blue)
a.text(.018,.075,'Test transmission',fontsize=8.7)
a.text(.353,.075,'Move the electrodes',fontsize=8.7)
a.text(.71,.075,'Test recovery of input',fontsize=8.7)
a=f.add_axes([.103,.118,.31,.25]);a.set_title('b   EEG spectral error',loc='left',pad=13,fontsize=10.5)
for j,r in e.iterrows():
 a.plot([0,1],[r.original_EEG_loss,r.candidate_EEG_loss],lw=1,color='#7D98A9',zorder=2)
 a.scatter([0,1],[r.original_EEG_loss,r.candidate_EEG_loss],s=21,c=[blue,green],zorder=3)
a.set_yscale('log');a.set_xlim(-.24,1.24);a.set_ylim(.1,50);a.set_xticks([0,1],['Source','Mixture'])
a.set_yticks([.1,1,10],['0.1','1','10']);a.minorticks_off();a.set_ylabel('Log-spectral loss');a.grid(axis='y',color=light)
a=f.add_axes([.615,.118,.36,.25]);a.set_title('c   Motor unit discharge error',loc='left',pad=13,fontsize=10.5,x=-.36)
a.axvline(0,color=gray,ls=':',lw=1)
for j,(_,r) in enumerate(d.iterrows()):
 x=r.relative_joint_reduction*100
 a.errorbar(x,2-j,xerr=[[x-r.CI95_low*100],[r.CI95_high*100-x]],fmt='o',color=green,capsize=3)
 a.text(x,2-j+.19,'%.1f'%x,ha='center',fontsize=8)
a.set_yticks([2,1,0],['Cabral','Pourreza','Darendeli']);a.set_ylim(-.5,2.65);a.set_xlim(-20,60);a.set_xlabel('Reduction in joint error (%)');a.grid(axis='x',color=light);a.set_axisbelow(True)
save(f,'S13')
