"""Statistics from locked feature tables. No simulation imports or data from training during scoring."""
from pathlib import Path
import os,hashlib,json
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np,pandas as pd
O=Path(__file__).resolve().parent
def sha(f):return hashlib.sha256((O/f).read_bytes()).hexdigest()
def load(n):return json.loads((O/n).read_text(encoding='utf8'))
def read(n):return pd.read_csv(O/(n+'.csv'),float_precision='round_trip')
def holm(p):
 idx=np.argsort(p);out=np.empty(len(p));out[idx]=np.minimum(1,np.maximum.accumulate(np.array(p)[idx]*np.arange(len(p),0,-1)))
 return out
def exact(z):
 # Joint exchange of both paired repetitions for each command. Observed centered values in eighths.
 d=np.rint((z-.5)*8).astype(int)
 assert np.allclose(d/8,z-.5)
 freq={0:1}
 for a in d:
  nxt={}
  for v,n in freq.items():
   for k in [v+a,v-a]:nxt[k]=nxt.get(k,0)+n
  freq=nxt
 assert sum(freq.values())==2**30
 return sum(n for k,n in freq.items() if k>=d.sum())/2**30
weights=np.random.default_rng(2026122116).multinomial(30,np.full(30,1/30),20000)/30
def stats(x,sim=False):
 x=np.asarray(x);assert x.shape==(30,) and np.isfinite(x).all()
 b=weights@x;lo,hi=np.quantile(b,[.025,.975])
 t=dict(mean=x.mean(),lo=lo,hi=hi)
 if sim:t.update(zip(['joint_lo','joint_hi'],np.quantile(b,[.0125,.9875])))
 return t
def evaluate():
 frozen=load('rules.json');l=load('sample.json')
 assert frozen['train']==sha('train.csv')
 df=read('test');p=read('test_power')
 assert set(df.seed)==set(l['test'])==set(p.seed) and not set(l['train'])&set(l['test'])
 assert len(df)==1800 and len(p)==450
 old=load('reference_rules.json')
 perf=[];hits=[];deltas=[];cross=[];effects=[];descriptive=[]
 for m in l['ratios']:
  pp=p[p.m1==m]
  for source in ['zero','M1','PMRF']:
   v=pp[pp.source==source].sort_values('seed')
   for k in (['orig_m1','cross_pct','gain_m1','gain_pmrf'] if source=='zero' else ['loss','crop_loss']):
    cross.append(dict(m1=m,source=source,variable=k,**stats(v[k])))
  scores={}
  for e in ['I','R']:
   x=df[(df.m1==m)&(df.emg==e)].pivot(index=['seed','rep'],columns='source',values='delta').sort_index()
   assert x.index.get_level_values('seed').tolist()==np.repeat(l['test'],2).tolist()
   data={k:x[k].to_numpy().reshape(30,2) for k in ['M1','PMRF','zero']}
   data['D']=data['M1']-data['PMRF']
   for k,y in data.items():
    deltas.append(dict(m1=m,emg=e,source=k,**stats(y.mean(1),k=='D' and m in [90,10] and e=='I')))
   for j,seed in enumerate(l['test']):
    effects.append(dict(seed=seed,m1=m,emg=e,**{k:y[j].mean() for k,y in data.items()}))
   rules=[dict(**r,mode='specific') for r in frozen['rules'] if r['m1']==m and r['emg']==e]
   base,=[r for r in old if r['target']=='source' and r['design']=='nominal' and r['emg']==e and r['dose']==10]
   rules.append(dict(first='M1',second='PMRF',sign=base['sign'],threshold=base['threshold'],mode='transfer'))
   for r in rules:
    a,b=r['first'],r['second'];task=a+'_'+b if r['mode']=='specific' else 'transfer'
    values=np.stack([data[a],data[b]],axis=1)
    margins=(values-r['threshold'])*r['sign']*np.array([1,-1])[None,:,None]
    pred=.5+.5*np.sign(margins);z=pred.mean(axis=(1,2))
    key=dict(m1=m,emg=e,task=task)
    for i,j,k in np.ndindex(pred.shape):
     hits.append(dict(**key,seed=l['test'][i],rep=k+1,truth=[a,b][j],value=values[i,j,k],hit=pred[i,j,k]))
    scores[e,task]=100*z
    primary=(m==50 and e=='I' and task!='transfer')
    perf.append(dict(**key,**stats(z*100),class1=pred[:,0].mean()*100,class2=pred[:,1].mean()*100,sign=r['sign'],threshold=r['threshold'],p=exact(z) if primary else np.nan))
  for k in ['M1_PMRF','M1_zero','PMRF_zero']:
   descriptive.append(dict(m1=m,task=k,**stats(scores['I',k]-scores['R',k])))
 a=pd.DataFrame(perf)
 ok=a.p.notna();assert ok.sum()==3
 a.loc[ok,'p_holm']=holm(a.loc[ok,'p'].values)
 for name,items in [('accuracy',a),('predictions',hits),('changes',deltas),('seed_changes',effects),('power_summary',cross),('I_minus_R',descriptive)]:
  pd.DataFrame(items).to_csv(O/(name+'.csv'),index=False)
 print(a.query("emg=='I'")[['m1','task','mean','lo','hi','p_holm']].round(4).to_string(index=False))
 print(pd.DataFrame(deltas).query("emg=='I' and source=='D'").round(6).to_string(index=False))
if __name__=='__main__':evaluate()
