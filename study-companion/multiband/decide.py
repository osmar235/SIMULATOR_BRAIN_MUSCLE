from pathlib import Path
import numpy as np, pandas as pd, json,hashlib
O=Path(__file__).resolve().parent
def sha(name):return hashlib.sha256((O/name).read_bytes()).hexdigest()
def read(name):return json.loads((O/name).read_text(encoding='utf8'))
sets={'alpha':['alpha'],'beta':['beta'],'gamma':['gamma'],'ab':['alpha','beta'],'abg':['alpha','beta','gamma']}
pairs=[('M1','PMRF'),('M1','zero'),('PMRF','zero')]
def datasets(tag):
 keys=read('sample.json')[tag]
 rows,info=[pd.read_csv(O/f'{tag}_{k}.csv',float_precision='round_trip') for k in ['rows','info']]
 assert len(rows)==3840 and len(info)==600 and set(rows.seed)==set(info.seed)==set(keys)
 df=rows.merge(info,on=['seed','idx'],how='inner')
 assert len(df)==4800
 for ch in ['EMG_I','EMG_R','EEG_I','EEG_R']:
  z=rows.loc[(rows.channel==ch)&(rows.idx==0)].sort_values(['seed','rep'])
  for mode in ['nominal','matched']:
   for arm in ['full','ab','alpha','beta','gamma','pooled']:
    arms=[arm] if arm!='pooled' else ['alpha','beta']
    d=df.loc[(df.channel==ch)&(df['mode']==mode)&(df.arm.isin(arms))]
    arrays={}
    for src in ['M1','PMRF','zero']:
     f=z if src=='zero' else d[d.source==src].sort_values(['seed','arm','rep'])
     assert f.seed.tolist()==np.repeat(keys,2 if src=='zero' else 2*len(arms)).tolist()
     v=f[['alpha','beta','gamma']].values.reshape(30,-1,3)
     if src=='zero' and arm=='pooled':v=np.tile(v,(1,2,1))
     arrays[src]=v
    for name,cols in sets.items():
     ix=[['alpha','beta','gamma'].index(c) for c in cols]
     for a,b in pairs:
      yield '/'.join([ch,mode,arm,name,a+'_'+b]),np.stack([arrays[a][...,ix],arrays[b][...,ix]],axis=1)
def freeze():
 rules={}
 for key,x in datasets('train'):
  centers=x.mean((0,2))
  var=x.var((0,2)).mean(0)
  assert min(var)>0
  rules[key]=dict(center=centers.tolist(),mid=centers.mean(0).tolist(),weight=((centers[0]-centers[1])/var).tolist())
 assert len(rules)==720
 frozen=dict(rules=rules,files={n:sha(n) for n in ['sample.json','train_rows.csv','train_info.csv','decide.py']})
 f=O/'rules.json'
 if not f.exists():
  assert not any((O/'sim'/f'{s}.npz').exists() for s in read('sample.json')['test'])
  f.write_text(json.dumps(frozen,indent=1),encoding='utf8')
 assert frozen==read(f.name)
 print('TRAIN LOCK',sha('rules.json'),flush=True)
def hit(rule,x):
 m=(x-np.array(rule['mid']))@np.array(rule['weight'])
 return .5+.5*np.sign(m)*np.array([1,-1])[None,:,None]
