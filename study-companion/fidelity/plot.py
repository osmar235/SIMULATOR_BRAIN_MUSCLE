"""Render Fig. 7 and Supplementary Figs. 21 and 22 from the supplied estimates."""
from pathlib import Path
import os
P=Path(__file__).resolve().parent
F=P.parent/'figures'; F.mkdir(exist_ok=True)
os.environ['MPLCONFIGDIR']=str(P/'cache')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd,numpy as np
navy='#153550';muted='#3D5C71';blue='#1765AB';rust='#BB481E';grid='#d9e3e9'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.3,'text.color':navy,'axes.labelcolor':navy,'xtick.color':muted,'ytick.color':muted,'axes.edgecolor':'#afc2cc','axes.spines.top':False,'axes.spines.right':False,'xtick.major.size':0,'ytick.major.size':0,'pdf.fonttype':42,'axes.linewidth':.65,'axes.titleweight':'bold','axes.titlesize':9.5,'axes.titlepad':8,'axes.titlelocation':'left'})
cols=[blue,rust]; marks=['o','s']
def fig(titles):
    f,axs=plt.subplots(2,2,figsize=(7.2,5.58))
    f.subplots_adjust(top=.848,bottom=.113,left=.096,right=.976,hspace=.64,wspace=.32)
    f.legend([Line2D([],[],color=c,lw=1.65,marker=m,ms=4.5) for c,m in zip(cols,marks)],['Interference EMG','Rectified EMG'],loc='upper center',bbox_to_anchor=(.5,1.008),ncol=2,frameon=False,fontsize=9)
    for i,a in enumerate(axs.flat):
        a.grid(axis='y',color=grid,linewidth=.6);a.set_axisbelow(True)
        a.set_title(titles[i]);a.text(-.2,1.067,'abcd'[i],transform=a.transAxes,fontsize=12,fontweight='bold')
    return f,axs.flat
def save(f,n):
    f.savefig(F/(n+'.pdf'),metadata={'CreationDate':None});f.savefig(F/(n+'.png'),dpi=300);plt.close(f)
def get(n):return pd.read_csv(P/(n+'.csv'))
def dot(a,dat,titles,limit,ref=None):
    x=np.arange(len(titles))
    for j,l in enumerate(['I','R']):
        y=dat[l].to_numpy()
        a.errorbar(x+(j-.5)*.215,y,yerr=np.maximum(0,np.stack([y-dat[l+'_lo'],dat[l+'_hi']-y])),fmt=marks[j],color=cols[j],ms=4,capsize=2.7,lw=1.2)
    a.set_xticks(x,titles);a.set_xlim(-.53,len(titles)-.47);a.set_ylim(*limit)
    if ref is not None:a.axhline(ref,color=muted,lw=.8,ls='--')
curves=get('curves');metrics=get('metrics');pred=get('prediction')
for band,name in [('beta','Fig7'),('alpha','FigS21')]:
    f,axs=fig(['EEG-EMG','EMG-EMG','Direction with new noise','Error with new noise'])
    groups=[]
    for i,pair in enumerate(['EEG','EMG']):
        a=axs[i];key=band+'_'+pair+'_command'
        for j,emg in enumerate(['interference','rectified']):
            d=curves[(curves.key==key)&(curves.emg==emg)]
            a.fill_between(d.dose,d.rel_lo,d.rel_hi,color=cols[j],alpha=.14,lw=0)
            a.plot(d.dose,d.relative_pct,color=cols[j],marker=marks[j],lw=1.5,ms=4)
        a.plot([-10,10],[-10,10],ls='--',lw=.85,color=muted,zorder=1)
        a.axhline(0,color=muted,lw=.45);a.set_xticks([-10,-5,0,5,10]);a.set_xlabel('Change in command amplitude (%)')
        a.set_ylabel('Mean coherence change (%)')
        a.set_ylim(*([(-12,12),(-15,15)] if band=='beta' else [(-12,12),(-26,26)])[i])
        groups.append(metrics[(metrics.key==key)&(metrics.noise=='new')&metrics.metric.isin(['direction_pct','correct_over_threshold_pct'])])
        vals=pred[(pred.key==key)&(pred.noise=='new')].RMSE.values
        for j,y in enumerate(vals):
            x=i+(j-.5)*.322
            axs[3].bar(x,y,width=.282,color=cols[j])
            axs[3].text(x,y-.9,f'{y:.2f}',ha='center',color='white',fontsize=7.7,weight='bold')
    a=axs[2];dot(a,pd.concat(groups),['Sign','Above\nthreshold']*2,(-5,104))
    a.set_ylabel('Correct comparisons (%)')
    a.axvline(1.5,color=grid,lw=.9)
    for k,label in enumerate(['EEG-EMG','EMG-EMG']):a.text(.25+.5*k,-.29,label,ha='center',transform=a.transAxes,weight='bold',fontsize=8)
    a=axs[3];a.set_xticks([0,1],['EEG-EMG','EMG-EMG']);a.set_xlim(-.5,1.5);a.axhline(np.sqrt(50),color=navy,ls='--',lw=1)
    a.set_ylim(0,8.4);a.set_ylabel('RMSE (percentage points)');a.text(.5,7.5,'Predicting zero',ha='center',fontsize=7.5)
    save(f,name)
f,axs=fig(['EEG-EMG at baseline','EMG-EMG at baseline','EEG-EMG at the center','EMG-EMG at the center'])
s=get('spatial_metrics');q=get('conditional')
for i,p in enumerate(['EEG','EMG']):
    a=axs[i]
    dot(a,s[(s.pair==p)&(s.metric=='larger_pct')],['Center','16 mm from center'],(-6,106))
    a.set_ylabel('Larger coherence (%)');a.set_xlabel('Position of electrode midpoint')
    a=axs[2+i]
    dot(a,q[(q.pair==p)&(q.metric=='direction')],['Interference','Rectified'],(35,103),50)
    a.set_ylabel('Correct direction (%)');a.set_xlabel('Larger coherence at baseline')
save(f,'FigS22')
