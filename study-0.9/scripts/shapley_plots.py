"""Render only the tabulated estimates and percentiles from 18 December."""
from pathlib import Path
import os
P=Path(__file__).resolve().parents[1]
os.environ.update(MPLCONFIGDIR=str(P/'cache'),MPLBACKEND='Agg')
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FormatStrFormatter
g=pd.read_csv(P/'inputs/grouped.csv');d=pd.read_csv(P/'inputs/contrast.csv')
ink='#182F43';blue='#1666A8';teal='#008175';orange='#C54B22';gray='#DBE4E9';violet='#7C4791'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.9,'axes.labelcolor':ink,'text.color':ink,'xtick.color':ink,'ytick.color':ink,'axes.edgecolor':'#8397a7','axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42,'axes.titleweight':'bold','axes.titlesize':9.2,'lines.linewidth':1.6,'lines.markersize':4})
models=['BrainEMG','MyoEqual','MyoFixed']
names=['BrainEMG','MyoGen, equal branches','MyoGen, fixed ends']
def save(fig,n):
    fig.savefig(P/f'figures/Fig{n}.pdf')
    fig.savefig(P/f'figures/Fig{n}.png',dpi=400)
    fig.savefig(P/f'cache/Fig{n}.png',dpi=140);plt.close(fig)
def key(c,ls,t):return Line2D([],[],c=c,ls=ls,label=t)
def frame():
    fig,axes=plt.subplots(2,3,figsize=(7.45,5.2),sharey='row',sharex=True)
    fig.subplots_adjust(left=.102,right=.989,top=.84,bottom=.127,wspace=.102,hspace=.44)
    for j,ax in enumerate(axes.ravel()):
        ax.set_axisbelow(True);ax.grid(axis='y',color=gray,lw=.58);ax.tick_params(length=2.5,pad=3,labelsize=8)
        ax.axvline(0,c='#94aab7',lw=.7,ls=':')
        ax.set_xlim(-13.4,13.4);ax.set_xticks(range(-12,13,4))
        ax.text(-.028,1.045,'abcdef'[j],transform=ax.transAxes,weight='bold',size=11)
        if j<3:ax.set_title(names[j],pad=7)
    fig.text(.548,.024,'Bipolar midpoint relative to mean endplate position (mm)',ha='center',size=9.4)
    return fig,axes
for n in ['5','S17']:
    fig,axes=frame()
    for j,model in enumerate(models):
        t=g.query('study=="P22" and model==@model and arm=="B"')
        x=t.query('gap==16').sort_values('offset')
        y=g.query('study=="P22" and model==@model and arm=="A" and gap==16').sort_values('offset')
        u=x.offset.to_numpy()
        ax,bx=axes[:,j]
        if n=='5':
            ax.plot(u,x.MSC_observer,'o-',color=blue)
            ax.plot(u,x.MSC_aligned,'--',color=orange)
            ax.plot(u,y.MSC_observer,':',color=ink)
            ax.set_ylim(-.036,1.05);ax.set_yticks([0,.25,.5,.75,1])
            bx.fill_between(u,x.MSC_polarity10.to_numpy(),x.MSC_polarity90.to_numpy(),color=blue,alpha=.22,lw=0)
            bx.plot(u,x.MSC_polarity,'o-',color=blue)
            bx.plot(u,x.MSC_weight,'s--',color=orange,ms=3,lw=1.1)
            bx.plot(u,x.MSC_residual,'^:',color=ink,ms=3,lw=1.1)
            bx.set_ylim(-1,.11);bx.set_yticks([-1,-.75,-.5,-.25,0])
        else:
            ax.plot(u,x.D_common,'s-',color=teal)
            ax.plot(u,x.D_polarity,'o-',color=blue)
            ax.plot(u,x.D_total,'D--',color=ink)
            ax.set_ylim(-37,3);ax.set_yticks([-35,-25,-15,-5,0])
            for gap,c,sty in [(8,orange,'s--'),(16,blue,'o-'),(20,teal,'^:')]:
                v=t.query('gap==@gap').sort_values('offset')
                for side in ([-1,1] if gap==20 else [0]):
                    w=v if not side else v[v.offset*side>0]
                    bx.plot(w.offset,w.MSC_polarity,sty,color=c)
            bx.plot(y.offset,y.MSC_polarity,':',color=ink)
            bx.set_ylim(-.85,.09);bx.set_yticks([-.8,-.6,-.4,-.2,0])
    axes[0,0].set_ylabel('Coherence with input' if n=='5' else 'Power ratio change (dB)')
    axes[1,0].set_ylabel('Shapley contribution' if n=='5' else 'Polarity contribution')
    if n=='5':
        keys=[[key(blue,'-','Interference EMG'),key(orange,'--','Signs aligned'),key(ink,':','Input withheld')],[key(blue,'-','Polarity'),Patch(fc='#cce0ee',label='10th to 90th percentiles'),key(orange,'--','Amplitude'),key(ink,':','Shape and phase')]]
    else:
        keys=[[key(teal,'-','Common response'),key(blue,'-','Polarity'),key(ink,'--','Total change')],[key(orange,'--','8 mm'),key(blue,'-','16 mm'),key(teal,':','20 mm'),key(ink,':','Input withheld, 16 mm')]]
    for ky,y0 in zip(keys,[.961,.48]):
        fig.legend(handles=ky,ncol=len(ky),frameon=False,loc='center',bbox_to_anchor=(.537,y0),fontsize=8.35,columnspacing=1.4,handlelength=2)
    save(fig,n)
keys=models+['MyoFDI','L40','L60','fan','narrow','wide','slant','compact','flat','spread','deep','layer','rot15','rot30','len20','len40','lenmix','tilt4','tilt8','tilt12','tiltmix','off','double','doubleoff','seg','segoff','oblique','both','bundle']
names=['BrainEMG','MyoGen, equal branches','MyoGen, fixed ends','MyoGen, two clusters','Fiber length 40 mm','Fiber length 60 mm','Fan of fibers','Narrow endplate band','Wide endplate band','Oblique endplate band','Reduced muscle width','Narrower depth range','Wider depth range','Deeper fibers','Superficial layer','Grid rotated 15°','Grid rotated 30°','Branches 60/40','Branches 70/30','Mixed 70/30 directions','Fiber tilt 4°','Fiber tilt 8°','Fiber tilt 12°','Mixed tilt directions','Lateral column','Two clusters','Clusters, lateral column','Separated clusters','Separated, lateral column','Oblique, lateral column','Branches 60/40 with tilt','Combined asymmetry']
z=d.query('gap==16 and arm=="B" and model!="base"').set_index('model').loc[keys]
assert len(z)==len(names)
fig=plt.figure(figsize=(7.45,7.65));ax=fig.add_axes([.269,.085,.653,.815])
yy=np.arange(len(z))
for i in range(0,len(z),2):ax.axhspan(i-.5,i+.5,color='#eef4f7',lw=0)
ax.axvline(0,color=ink,lw=.85)
for y in [3.5,16.5]:ax.axhline(y,color='#a5bbc8',lw=.9)
for j,(tag,c,m,t) in enumerate([('MSC_polarity',blue,'o','Polarity'),('MSC_weight',orange,'^','Amplitude'),('MSC_total',ink,'D','Total change')]):
    ax.scatter(z[tag],yy+(j-1)*.19,s=18,color=c,edgecolors='white',linewidths=.4,label=t,marker=m,zorder=4)
    if j==0:ax.hlines(yy-.19,z[tag+'_10'],z[tag+'_90'],color=c,lw=.95,alpha=.75)
ax.set_ylim(len(z)-.5,-.5);ax.set_yticks(yy,names,fontsize=8.2)
ax.set_xlim(-.5,1.04);ax.set_xticks(np.arange(-2,6)/5)
ax.set_axisbelow(True);ax.grid(axis='x',color=gray);ax.tick_params(axis='y',length=0,pad=5);ax.spines['left'].set_visible(False)
ax.set_xlabel('Difference in coherence or contribution (outer positions minus center)',labelpad=7,fontsize=8.9)
for i,cnt in enumerate(z.MSC_polarity_positive):ax.text(1.052,i,str(int(cnt)),transform=ax.get_yaxis_transform(),ha='center',va='center',color=blue if cnt==48 else orange,size=8,weight='bold')
ax.text(1.052,1.012,'n / 48',transform=ax.transAxes,ha='center',color=blue,size=8,weight='bold')
ax.legend(frameon=False,loc='center',bbox_to_anchor=(.27,1.069),ncol=3,fontsize=9.3)
save(fig,'S16')
