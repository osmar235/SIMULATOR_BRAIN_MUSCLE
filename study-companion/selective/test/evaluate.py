"""Recompute locked predictions, exact tests and paired bootstrap using only the local summary files."""
from pathlib import Path
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
import numpy as np,pandas as pd,json,hashlib
O=Path(__file__).resolve().parent
def sha(f):return hashlib.sha256((O/f).read_bytes()).hexdigest()
def read(f):return json.loads((O/f).read_text(encoding='utf8'))
def frame(name):return pd.read_csv(O/(name+'.csv'),float_precision='round_trip')
def holm(x):
 o=np.argsort(x);p=np.empty(len(o));p[o]=np.minimum(1,np.maximum.accumulate(np.asarray(x)[o]*np.arange(len(o),0,-1)))
 return p
def exact(acc):
 # Two classes x two paired repetitions per seed, or one of each in the sham control.
 r=np.rint((acc-.5)*8).astype(int)
 assert np.allclose(r,(acc-.5)*8)
 hist=np.array([1],np.int64)
 for a in abs(r):
  hist=np.pad(hist,(0,2*a))+np.pad(hist,(2*a,0))
 assert hist.sum()==2**len(acc)
 return hist[abs(r).sum()+r.sum():].sum()/float(hist.sum())
weights=np.random.default_rng(2026122100).multinomial(30,np.full(30,1/30),20000)/30
def stats(v):
 assert v.shape==(30,) and np.isfinite(v).all()
 lo,hi=np.quantile(weights@v,[.025,.975])
 return dict(mean=float(v.mean()),lo=lo,hi=hi)
def evaluate():
 lock=read('training_lock.json')
 for key,f in [('rules','rules.json'),('train','train.csv')]:assert lock[key]==sha(f)
 new=frame('test');train=frame('train')
 assert sorted(new.seed.unique())==lock['test_ids'] and len(new)==1440 and len(train)==1440
 assert not set(train.seed)&set(new.seed)
 groups=[];allhits=[];details=[];scores={};difference=[]
 for rule in read('rules.json'):
  target=rule['target'];form=rule['emg'];design=rule['design'];dose=rule['dose']
  for d in [dose] if dose else [5,7.5,10]:
   a=new[(new.dose==d)&(new.design==design)&(new.emg==form)]
   x=a.pivot(index=['seed','rep'],columns='source',values='delta').sort_index()
   z=a.pivot(index=['seed','rep'],columns='source',values='sham').sort_index()
   assert (z.M1==z.PMRF).all() and len(x)==60 and x.index.get_level_values('seed').tolist()==np.repeat(lock['test_ids'],2).tolist()
   x1=x.PMRF if target=='PMRF_zero' else x.M1
   x2=x.PMRF if target=='source' else z.M1
   variants=[('source' if dose else 'pooled',x1.to_numpy().reshape(30,2),x2.to_numpy().reshape(30,2))]
   if target!='source':variants[0]=(target,*variants[0][1:])
   if target=='source' and dose and form=='I':
    null=z.M1.to_numpy().reshape(30,2)
    variants.append(('sham',null[:,:1],null[:,1:]))
   for label,aa,bb in variants:
    vals=np.stack([aa,bb],axis=1)
    winning=(vals-rule['threshold'])*rule['sign']*np.array([1,-1])[None,:,None]
    hits=.5+.5*np.sign(winning)
    acc=hits.mean(axis=(1,2))
    key=(label,design,form,d)
    scores[key]=acc*100
    family='descriptive'
    if label=='source' and form=='I':family='primary'
    elif label.endswith('_zero'):family='secondary'
    group=dict(task=label,design=design,emg=form,dose=d)
    groups.append(dict(**group,family=family,**stats(acc*100),sensitivity=hits[:,0].mean()*100,specificity=hits[:,1].mean()*100,threshold=rule['threshold'],sign=rule['sign'],p=exact(acc) if family!='descriptive' else np.nan,correct=hits.sum(),nobs=hits.size))
    for j,s in enumerate(lock['test_ids']):
     for c in range(2):
      for r in range(vals.shape[2]):
       allhits.append(dict(**group,seed=s,rep=r+1,truth=c,delta=vals[j,c,r],hit=hits[j,c,r]))
    if label=='source':
     for name,vec in [('M1',aa),('PMRF',bb),('zero',z.M1.to_numpy().reshape(30,2)),('M1-PMRF',aa-bb)]:
      details.append(dict(**group,measure=name,**stats(vec.mean(axis=-1))))
 out=pd.DataFrame(groups)
 for name in ['primary','secondary']:
  sel=out.family==name
  assert sel.sum()==6
  out.loc[sel,'p_holm']=holm(out.loc[sel,'p'].values)
 for kind in ['nominal','matched']:
  for d in [5,7.5,10]:
   def v(t='source',f='I',k=kind,n=d):return scores[t,k,f,n]
   for what,val in [('I_minus_R',v()-v(f='R')),('dose_minus_5',v()-v(n=5)),('specific_minus_pooled',v()-v(t='pooled'))]:
    difference.append(dict(design=kind,dose=d,contrast=what,**stats(val)))
   if kind=='nominal':difference.append(dict(design=kind,dose=d,contrast='nominal_minus_matched',**stats(v()-v(k='matched'))))
 for name,df in [('classification',out),('predictions',allhits),('coherence_effects',details),('differences',difference)]:
  pd.DataFrame(df).to_csv(O/(name+'.csv'),index=False)
 power=new.drop_duplicates(['seed','design','dose','source'])
 assert len(power)==360
 tab=[]
 for (design,d,source),a in power.groupby(['design','dose','source']):
  for k in ['power_loss_pct','reduced_pct']:
   tab.append(dict(design=design,dose=d,source=source,metric=k,**stats(a[k].to_numpy())))
 pd.DataFrame(tab).to_csv(O/'power.csv',index=False)
 print(out[['task','design','emg','dose','mean','lo','hi','sensitivity','specificity','p','p_holm']].round(5).to_string(index=False))
if __name__=='__main__':evaluate()
