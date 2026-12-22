from decide import *
def exact(z,bilateral=False):
 steps=np.rint(z*16).astype(int)
 assert np.allclose(steps/16,z)
 counts={0:1}
 for a in steps:
  out={}
  for v,n in counts.items():
   for key in (v+a,v-a):out[key]=out.get(key,0)+n
  counts=out
 assert sum(counts.values())==2**30
 target=steps.sum()
 return sum(n for k,n in counts.items() if (abs(k)>=abs(target) if bilateral else k>=target))/2**30
def adjust(df,n):
 idx=df.p.dropna().sort_values().index
 assert len(idx)==n,len(idx)
 df.loc[idx,'holm']=np.minimum(1,np.maximum.accumulate(df.loc[idx,'p'].values*np.arange(n,0,-1)))
wt=np.random.default_rng(3681221099).multinomial(30,np.full(30,1/30),20000)/30
def stats(values):
 assert values.shape==(30,)
 lo,hi=np.quantile(wt@values,[.025,.975])
 return dict(mean=100*values.mean(),lo=100*lo,hi=100*hi)
def evaluate():
 freeze()
 lock=read('sample.json')
 assert not set(lock['train'])&set(lock['test'])
 rules=read('rules.json')['rules']
 scores={};raw=[];accuracy=[];improvements=[]
 for key,x in datasets('test'):
  channel,mode,arm,feat,task=key.split('/')
  r=rules[key]
  results=hit(r,x)
  z=results.mean((1,2))
  # Independently check predictions from squared distances to class means.
  center=np.array(r['center'])
  scale=np.array(r['weight'])/(center[0]-center[1])
  assert min(scale)>0
  dist=[((x-m)**2*scale).sum(-1) for m in center]
  assert np.array_equal(results,.5+.5*np.sign(dist[1]-dist[0])*np.array([1,-1])[None,:,None])
  scores[channel,mode,arm,feat,task]=z
  eligible=channel=='EMG_I' and ((arm in ['full','ab','pooled'] and feat=='ab') or (arm in ['alpha','beta'] and arm==feat))
  row=dict(channel=channel,design=mode,arm=arm,features=feat,task=task)
  accuracy.append(dict(**row,**stats(z),first=results[:,0].mean()*100,second=results[:,1].mean()*100,p=exact(z-.5) if eligible else np.nan))
  for i,seed in enumerate(lock['test']):
   for j,truth in enumerate(task.split('_')):
    for k,h in enumerate(results[i,j]):
     raw.append(dict(**row,seed=seed,truth=truth,rep=k%2+1,applied=['alpha','beta'][k//2] if arm=='pooled' else arm,hit=h))
  if feat in ('ab','abg'):
   prev='beta' if feat=='ab' else 'ab'
   gain=z-scores[channel,mode,arm,prev,task]
   gate=channel=='EMG_I' and arm in ['full','ab','pooled'] and task=='M1_PMRF' and feat=='ab'
   primary=gate and arm=='full' and mode=='nominal'
   improvements.append(dict(**row,over=prev,**stats(gain),better=sum(gain>0),worse=sum(gain<0),same=sum(gain==0),
    primary_p=exact(gain,True) if primary else np.nan,p=exact(gain,True) if gate and not primary else np.nan))
 a=pd.DataFrame(accuracy);g=pd.DataFrame(improvements)
 adjust(a,30);adjust(g,5)
 assert len(a)==720 and g.primary_p.notna().sum()==1
 for name,table in [('accuracy',a),('gains',g),('predictions',pd.DataFrame(raw))]:table.to_csv(O/(name+'.csv'),index=False)
 print(g[g.primary_p.notna()|g.p.notna()].round(5).to_string(index=False))
 print(a[(a.channel=='EMG_I')&(a.p.notna())].round(4).to_string(index=False))
if __name__=='__main__':evaluate()
