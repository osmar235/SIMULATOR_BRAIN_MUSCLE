from pathlib import Path
import os
P=Path(__file__).resolve().parent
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
 im=Image.open(F/f'Fig{i}.png');im.thumbnail((1280,1152));im.save(P/f'preview/Fig{i}.png');plt.close(f)
data13=pd.read_csv(P/'data/FigS13.csv')
e=data13.loc[data13.block=='b'].reset_index(drop=True)
d=data13.loc[data13.block=='c'].reset_index(drop=True)

assert np.allclose(d.relative_joint_reduction,[.2624,.4262,.3317],atol=.00006)
assert len(e)==2 and e.n.eq(6).all()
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
a=f.add_axes([.042,.088,.429,.28]);a.set_title('b   EEG spectral error',loc='left',pad=12,fontsize=10.5)
a.axis('off');a.set_xlim(0,1);a.set_ylim(0,1)
a.text(0,.90,'Held-out group  (n = 6)',fontsize=9.2)
a.text(.02,.68,'EEG model',fontweight='bold',fontsize=9.2)
a.text(.98,.68,'Mean error',fontweight='bold',fontsize=9.2,ha='right')
a.plot([0,1],[.625,.625],color=navy,lw=.8)
for j,r in e.iterrows():
 y=.49-j*.205
 a.text(.02,y,r.condition,fontsize=9.3)
 a.text(.98,y,f'{r.mean_squared_log_spectral_error:.4f}',fontsize=10,ha='right',fontweight='bold',color=[blue,green][j])
 a.plot([0,1],[y-.062,y-.062],color=light,lw=.85)
a.text(0,.047,f'Error decreased in {int(e.n_lower_with_background.iloc[1])} of {int(e.n.iloc[0])} participants.',fontsize=8.6,color=gray)
a=f.add_axes([.615,.118,.36,.25]);a.set_title('c   Motor unit discharge error',loc='left',pad=13,fontsize=10.5,x=-.36)
a.axvline(0,color=gray,ls=':',lw=1)
for j,(_,r) in enumerate(d.iterrows()):
 x=r.relative_joint_reduction*100
 a.errorbar(x,2-j,xerr=[[x-r.CI95_low*100],[r.CI95_high*100-x]],fmt='o',color=green,capsize=3)
 a.text(x,2-j+.19,'%.1f'%x,ha='center',fontsize=8)
a.set_yticks([2,1,0],['Cabral','Pourreza','Darendeli']);a.set_ylim(-.5,2.65);a.set_xlim(-20,60);a.set_xlabel('Reduction in joint error (%)');a.grid(axis='x',color=light);a.set_axisbelow(True)
save(f,'S13')
