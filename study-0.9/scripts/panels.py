from art import *
def head(x,y):
 el(x-35,y,10,21,sky,slate);el(x+35,y,10,21,sky,slate)
 plt.gca().add_patch(Polygon([(x-9,y-31),(x,y-46),(x+9,y-31)],facecolor=sky,edgecolor=slate))
 el(x,y,70,76,sky,ink,1.1)
 for j in range(-2,3):
  for i in range(-2,3):
   if abs(j)+abs(i)>3:continue
   if (i,j)==(-1,0):el(x+i*13,y,12,12,blue,'white',1,5)
   else:el(x+i*13,y+j*13,5,5,'#88A6C1')
def mini(x,y,c):
 path([x-46,y,x-29,y-3,x-17,y-31,x+29,y-9,x+42,y-4,x+44,y-2,x+49,y,x+11,y+5,x+5,y+30,x-46,y],'#ad6357',.86,'#F6CAB8',3)
 for j in [-1,0,1]:
  path([x-38,y,x-20,y+13*j,x+10,y+14*j,x+37,y+j*2],'#B86655',.62,z=4)
 for dx in [-11,11]:
  el(x+dx,y,13,13,ink,'white',.9,6);el(x+dx,y,7,7,c,'white',.45,7)
  line(x+dx,y-6,x+dx,y-16,c,1.1,6)
 line(x-11,y-16,x+11,y-16,c,1.1,6)
def second():
 canvas(662)
 for j in range(2):
  l=8+j*388
  col=[blue,mauve][j]
  title(l,15,'ab'[j],['Scalp and muscle','Two muscles on the same side'][j])
  box(l,40,356,142,[sky,'#F5F0F8'][j])
  if not j:head(l+83,102)
  else:mini(l+83,101,mauve)
  mini(l+272,101,teal)
  txt(l+83,161,['C3 EEG','EMG B'][j],9.2,col,1,'center');txt(l+272,161,'EMG A',9.2,teal,1,'center')
  line(l+141,102,l+215,102,slate,1.1,3,':')
  txt(l+178,88,'Pair',8.3,slate,False,'center')
  for k in range(2):
   y=211+104*k
   txt(l,y,['Signed EMG','Full-wave rectification'][k],9.7,ink,1)
   txt(l+352,y,[['EEG  ×  A','EEG  ×  |A|'],['B  ×  A','|B|  ×  |A|']][j][k],9.7,col,1,'right')
   for m in range(2):
    lab=[['EEG','EEG'],['B','|B|']][j][k] if not m else ['A','|A|'][k]
    key=[['EEG','EEG'],['B','Br']][j][k] if not m else ['A','Ar'][k]
    cc=col if not m else teal
    rect=key.endswith('r')
    yy=y+32+m*38
    txt(l+1,yy,lab,8.6,cc,1)
    z=D[key][:300];scale=max(abs(D[key[0]][:300]).max(),abs(D[key[0]+'r'][:300]).max()) if key!='EEG' else max(abs(z))
    wave(l+39,yy+(10 if rect else 0),314,23 if rect else 15,z,cc,True,scale,.76)
   if not k:line(l,y+92,l+354,y+92,pale)
  line(l+292,411,l+344.33,411,ink,1.5);txt(l+284,411,'100 ms',8,slate,False,'right')
 line(379,35,379,421,pale)
 line(9,433,747,433,pale,.9)
 title(9,457,'c','Oscillation and amplitude envelope')
 txt(10,487,'Signed EEG',9.3,blue,1);txt(10,504,'13 to 30 Hz',8.5,slate)
 z=D['e_beta']
 wave(167,496,575,26,z,blue,True,lw=.86)
 txt(10,560,'Amplitude',9.3,ink,1);txt(10,577,'250 ms window',8.5,slate)
 for key,c in [('analytic',rust),('rms',teal)]:
  wave(167,599,575,59,D[key],c,True,scale=max(D['analytic'].max(),D['rms'].max()),lw=1.5)
 for n in range(5):
  xx=167+575*n/4;txt(xx,613,str(n*.5).rstrip('0').rstrip('.')+' s',8,slate,False,'center')
  line(xx,599,xx,603,slate,.65)
 line(171,641,195,641,rust,1.7);txt(201,641,'Mean Hilbert magnitude',8.8)
 line(461,641,485,641,teal,1.7);txt(491,641,'Root mean square',8.8)
 save(2)
def forest():
 canvas(612)
 t=pd.read_csv(I/'archived_tests.csv')
 s=pd.read_csv(I/'direction.csv')
 assert len(t)==1152
 q=t.query("arm!='EEGclean_EMG' and kind=='attenuation' and method_or_comparison=='Fourier' and condition=='loss5' and effective_s==108")
 v=s.query("stim=='beta' and seconds==108 and method=='Fourier' and loss_pct==5 and subset=='all30' and scope=='band'")
 assert len(v)==12
 title(9,14,'a','Mean decrease in coherence after a 5% reduction in input amplitude')
 txt(34,42,'Signal pair',9.3,slate,1)
 for j,(band,lbl) in enumerate([('alpha','Alpha   5 to <13 Hz'),('beta','Beta   13 to <30 Hz')]):
  x=226+j*270
  txt(x+103,42,lbl,9.3,slate,1,'center')
  for n in [0,.005,.010,.015,.020]:
   xx=x+n*10100
   line(xx,57,xx,238,slate if n==0 else pale,.8,1,':' if n==0 else '-')
   txt(xx,251,'0' if not n else '%.3f'%n,8,slate,False,'center')
  for h,arm in enumerate(['EEG_EMG','EMG_EMG']):
   for k,rep in enumerate(['interference','rectified']):
    y=78+h*97+k*40
    z=q[(q.arm==arm)&(q.band==band)&(q.readout==rep)].iloc[0]
    c=[blue,mauve][h]
    if not j:
     txt(34,y,[['EEG with A','EEG with |A|'],['B with A','|B| with |A|']][h][k],10,c,1)
    for e in [z.ci025,z.ci975]:
     xx=x+10100*e;line(xx,y-5,xx,y+5,c,1.04,4)
    line(x+10100*z.ci025,y,x+10100*z.ci975,y,c,1.6,4)
    xx=x+10100*z['mean']
    if k:box(xx-5,y-5,10,10,'white',c,.2,1.6,5)
    else:el(xx,y,11,11,c,'white',.7,5)
    if z.reject:txt(xx,y-13,'*',12,c,1,'center')
 line(16,147,742,147,pale,.75)
 txt(34,278,'Mean difference in magnitude-squared coherence with 95% paired bootstrap intervals',8.7,slate)
 line(9,301,746,301,pale)
 title(9,328,'b','Individual comparisons in which beta coherence decreased')
 for j in range(2):
  x=211+269*j
  txt(x+116,362,['Same noise across recordings','New noise in baseline'][j],9.6,ink,1,'center')
  for h,arm in enumerate(['EEG_EMG','EMG_EMG']):
   for k,rep in enumerate(['interference','rectified']):
    y=394+h*101+k*42
    z=v[(v.pair==arm)&(v.emg==rep)&(v.noise==['fixed','other'][j])].iloc[0]
    assert z.neutral==0
    c=[blue,mauve][h]
    if not j:txt(34,y,[['EEG with A','EEG with |A|'],['B with A','|B| with |A|']][h][k],10,c,1)
    for n in range(30):
     xx=x+12.8*(n%15);yy=y+(n//15-.5)*12.6
     solid=n<z.down
     if k:box(xx-4.2,yy-4.2,8.4,8.4,c if solid else '#E2E8ED',rad=1,z=3)
     else:el(xx,yy,9,9,c if solid else '#E2E8ED')
    txt(x+199,y,f'{z.down}/30',9.5,c,1)
 line(16,466,742,466,pale,.8)
 txt(34,578,'Each symbol represents one paired realization, sorted by direction within each row.',8.9,slate)
 txt(34,597,'Colored symbols indicate a decrease. Gray symbols indicate an increase.',8.9,slate)
 save(7)
def envelope():
 canvas(585)
 t=pd.read_csv(I/'processing.csv')
 for j,(kind,lab) in enumerate([('MSC','Coherence of beta oscillations'),('analytic','Correlation of Hilbert amplitudes'),('rms','Correlation of root mean square amplitudes')]):
  y=17+j*185
  title(9,y,'abc'[j],lab)
  for n,(arm,rep,lbl) in enumerate([('EEG_EMG','I','EEG with A'),('EEG_EMG','R','EEG with |A|'),('EMG_EMG','I','B with A'),('EMG_EMG','R','|B| with |A|')]):
   col=[blue,mauve][n//2]
   yy=y+31+30*n
   txt(34,yy,lbl,9,col,1)
   z=t[(t.arm==arm)&(t.representation==rep)].pivot(index='seed',columns='control',values=kind)
   dd=(z[0]-z[1]).values
   def pos(v):return 193+470*((v+.05)/.4 if not j else (v+.30)/.60)
   for h,v in enumerate(np.sort(dd)):
    el(pos(v),yy+((h*7)%11-5)*1.43,4.5,4.5,'#AACCE6' if n<2 else '#CCB4DE',z=2)
   v1,v2,v3=np.quantile(dd,[.25,.5,.75])
   line(pos(v1),yy,pos(v3),yy,col,2.2,5)
   el(pos(v2),yy,9,9,col,'white',.8,6)
   txt(740,yy,'%+.3f'%v2,9,col,1,'right')
  for tick in ([0,.1,.2,.3] if j==0 else [-.3,-.15,0,.15,.3]):
   line(pos(tick),y+15,pos(tick),y+137,slate if tick==0 else pale,.8,1,':' if tick==0 else '-')
   txt(pos(tick),y+151,str(tick),8.6,slate,False,'center')
  if j<2:line(10,y+170,748,y+170,pale)
 txt(385,566,'Shared command minus independent command',9.8,ink,1,'center')
 save('S14')
if __name__=='__main__':
 first();second();forest();envelope()

