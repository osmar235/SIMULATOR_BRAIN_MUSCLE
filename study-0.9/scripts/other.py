from art import *
import art as g
r=pd.read_csv(I/'trials.csv')
canvas(670)
title(10,19,'a','EEG and interference EMG during a single trial')
txt(748,19,'Beta amplitude   −10% or +10%',9.4,rust,1,'right')
for dur,y in [(2,55),(5,89)]:
 txt(10,y,f'{dur} s event',9.7,ink,1)
 box(103,y-11,624,22,smoke,rad=1)
 for left,name,c in [(10-dur,'Ref.',blue),(15,'Event',rust)]:
  box(103+left*26,y-11,dur*26,22,c,rad=1,z=1)
  txt(103+(left+dur/2)*26,y,name if dur==2 or left==15 else 'Reference',8.9,'white',1,'center')
for t in [0,5,8,10,15,17,20,24]:
 x=103+t*26;line(x,101,x,106,slate);txt(x,118,str(t),8.6,slate,False,'center')
txt(103,138,'Time from trial onset (s)',9.2,slate)
txt(729,138,'5, 10, 20 or 40 trials per series',9.2,ink,True,'right')
line(8,153,752,153)
for i in range(4):
 left=10+373*(i%2);top=176+211*(i//2)
 dur=[2,5][i%2];key='loss' if i<2 else 'correct'
 title(left,top,'bcde'[i],f'{dur} s events')
 ax=g.f.add_axes([(left+56)/760,1-(top+167)/670,300/760,148/670])
 ax.grid(axis='y',color=pale,lw=.65);ax.set_axisbelow(True)
 ax.set_ylim(-1,53);ax.set_yticks(range(0,51,10));ax.set_xticks(range(4),[5,10,20,40]);ax.set_xlim(-.21,3.2)
 if i<2:ax.axhline(50,ls=':',color=slate)
 ax.set_ylabel('Direction error (%)' if i<2 else 'Correct above threshold (%)')
 if i>=2:ax.set_xlabel('Trials per series')
 for h,(name,label,col,sym) in enumerate(zip(['Hann','Morlet_fixed','Morlet6','Local','Area'],['Fourier','Fixed Morlet','Morlet 6','Local coherence','Significant area'],[blue,'#7890A2',teal,mauve,rust],'osD^P')):
  z=r[(r.method==name)&(r.duration==dur)&(r.dose=='pm10')&(r.trials>1)].sort_values('trials')
  assert z.trials.tolist()==[5,10,20,40]
  if name=='Hann' and dur==5: assert abs(z.loss.iloc[-1]-1/60)<1e-10 and abs(z.correct.iloc[-1]-13/36)<1e-10
  ax.plot(range(4),100*z[key],marker=sym,c=col,label=label,lw=1.7 if h==0 else 1.23,ms=7 if h==0 else 4,mfc='none' if h==0 else col,ls='--' if h in (1,3) else '-')
g.f.legend(*ax.get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.013),ncol=5,fontsize=8.8,frameon=False,columnspacing=1.2,handlelength=1.6)
save(8)
