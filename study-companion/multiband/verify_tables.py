"""A second scoring path, working only from tabulated changes."""
import json, numpy as np, pandas as pd
from pathlib import Path
O=Path(__file__).resolve().parent
def check():
 acc=pd.read_csv(O/'accuracy.csv')
 pred=pd.read_csv(O/'predictions.csv')
 lock=json.loads((O/'sample.json').read_text())
 keys=['channel','design','arm','features','task']
 assert len(pred)==100800
 assert set(pred.seed)==set(lock['test']) and set(lock['train']).isdisjoint(pred.seed)
 g=pred.groupby(keys+['seed']).hit.mean().groupby(level=[0,1,2,3,4]).mean()*100
 assert np.allclose(g,acc.set_index(keys).sort_index()['mean'])
 # Repeat the pre-specified primary comparison using no serialized model weights.
 labels=['M1','PMRF']
 def table(tag):
  f=pd.read_csv(O/f'{tag}_rows.csv')
  p=pd.read_csv(O/f'{tag}_info.csv')
  z=f[(f.channel=='EMG_I')&f.idx.isin([1,2])].merge(p[(p.arm=='full')&(p['mode']=='nominal')],on=['seed','idx'],validate='many_to_one')
  assert len(z)==120
  return z.sort_values(['seed','rep','source'])
 tr=table('train');te=table('test')
 for features,cols in [('beta',['beta']),('ab',['alpha','beta']),('abg',['alpha','beta','gamma'])]:
  group=tr.groupby('source')[cols]
  mid=group.mean().loc[labels].values
  var=group.var().mean().values
  ds=np.stack([(((te[cols].values-m)**2)/var).sum(1) for m in mid],1)
  hits=np.array(labels)[ds.argmin(1)]==te.source.values
  f=pred.query('channel=="EMG_I" and arm=="full" and design=="nominal" and task=="M1_PMRF" and features==@features')
  assert np.array_equal(hits,f.sort_values(['seed','rep','truth']).hit.values)
 print('Verified 720 scores and primary classifications independently.')
if __name__=='__main__':check()
