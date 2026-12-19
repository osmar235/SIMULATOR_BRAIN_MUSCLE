from art import *
import art as g
with np.load(I/"sum.npz") as z:a1,a2=z["interference"],z["individual"]
t=pd.read_csv(I/'sources.csv')
t=t[(t.bank=='H')&(t.condition=='both')]
canvas(664)
title(8,16,'a','Signals from one bipolar electrode pair')
txt(748,17,'Same 300 ms of activity',9.4,slate,True,'right')
for i,(z,name,eq,c) in enumerate([(a1,'Interference EMG',r'$\sum_i u_i$',teal),(abs(a1),'Rectified EMG',r'$|\sum_i u_i|$',teal),(a2,'Rectify each unit',r'$\sum_i |u_i|$',rust)]):
 y=[83,162,279][i]
 if i==2:
  box(8,183,742,106,'#fdf1ec')
  txt(20,199,'Model control requiring each motor unit signal',9.6,rust,1)
 txt(20,y-[3,20,28][i],name,9.5,c,1)
 txt(208,y-[3,20,28][i],eq,13,c,False,'center')
 wave(266,y,467,71,z,c,True,scale=max(a2),lw=1.05)
txt(265,307,'0',8.6,slate,False,'center')
for k in range(1,4):txt(266+k*467/3,307,str(100*k),8.6,slate,False,'center')
txt(500,326,'Time from start of excerpt (ms)',9,ink,False,'center')
line(10,347,750,347)
for j,src in enumerate(['M1','PMRF']):
 title(8+j*379,373,'bc'[j],['M1 projection, 15 to 30 Hz','PMRF projection, 5 to 10 Hz'][j])
 ax=g.f.add_axes([.076+j*.499,.169,.410,.237])
 for k,(model,lab,c) in enumerate([('c216','Adaptive pool',blue),('MyoGen72','MyoGen',rust)]):
  for i,metric in enumerate(['CST','raw','rect_sum','sum_rect']):
   r=t[(t.model==model)&(t.readout==metric)&(t.source==src)]
   n=int((r.p_Holm24<=.05).sum())
   assert len(r)==12 and n==([[12,12,11,12],[12,12,11,12]] if j==0 else [[12,12,0,12],[12,10,0,12]])[k][i]
   x=i+(.17 if k else -.17)
   ax.bar(x,n,width=.30,color=c,label=lab if i==0 else None)
   ax.text(x,n+.26,str(n),ha='center',weight='bold',color=c)
 ax.set_axisbelow(True);ax.grid(axis='y',color=pale);ax.set_ylim(0,14.2);ax.set_yticks([0,3,6,9,12]);ax.set_ylabel('Detections out of 12')
 ax.set_xticks(range(4),['Pooled\ndischarges','Interference\nEMG','Rectified\nEMG','Individual\ncontrol'],fontsize=8)
g.f.legend(*ax.get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.013),ncol=2,frameon=False,fontsize=9.6)
save(3)
