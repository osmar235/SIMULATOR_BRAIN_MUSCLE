"""Reconstruct the 2x2 cells and noise contrasts from synthetic cross-spectral matrices only."""
from pathlib import Path
import numpy as np,pandas as pd,json
P=Path(__file__).resolve().parent
meta=json.loads((P/'analysis.json').read_text())
with np.load(P/'spectra.npz') as g:
 S=g['cross'];ids=g['seed'];assert np.array_equal(g['bins'],np.arange(13,30))
assert S.shape==(30,17,18,18) and np.allclose(S,S.conj().swapaxes(-2,-1)) and ids.tolist()==meta['seed_order']
units=np.eye(18)
def bilinear(x,y):return np.einsum('i,sfij,j->sf',x,S,y)
def coh(x,y):
 return (abs(bilinear(x,y))**2/(bilinear(x,x).real*bilinear(y,y).real)).mean(axis=1)
d=pd.read_csv(P/'by_seed.csv')
u=pd.read_csv(P/'summary.csv')
p=pd.read_csv(P/'power.csv')
assert len(d)==960 and len(p)==240
err=[]
def compare(x,y):
 z=np.max(np.abs(np.array(x)-np.array(y)))
 assert z<1e-10,z
 err.append(float(z))
def val(k):
 assert k.seed.tolist()==ids.tolist()
 return k
rng=np.random.Generator(np.random.PCG64(20261219))
ix=rng.integers(0,30,(20000,30))
for version,weights in meta['source_weights'].items():
 a,b,c=np.sqrt(weights);src=[a*units[j] for j in (0,1)]
 bg=[b*units[j]+c*units[j+1] for j in (2,4)]
 for t in (0,1):
  for j in (0,1):
   z=val(p[(p.weights==version)&(p.attenuated==t)&(p.new_background==j)])
   compare(z.sbr,10*np.log10(bilinear(src[t],src[t]).real.sum(1)/bilinear(bg[j],bg[j]).real.sum(1)))
 for arm in ['EEG_EMG','EMG_EMG']:
  for code,r in enumerate(['interference','rectified']):
   def C(m,t,new=0):
    y=units[6+code*3+m]
    x=src[t]+bg[new] if arm=='EEG_EMG' else units[12+code*3+m]
    return coh(y,x)
   for noise,i,j in [('fixed',0,0),('private',2,0),('background',0,1),('both',2,1)]:
    def subset(z):return z[(z.weights==version)&(z.noise==noise)&(z.pair==arm)&(z.representation==r)]
    t=val(subset(d));ref=C(i,0,j)
    compare(t.reference,ref)
    intervals=subset(u).set_index('effect')
    for name,m,o in [('zero',0,0),('motor',1,0),('source',0,1),('joint',1,1)]:
     h=C(m,o);compare(h,t['C_'+name]);v=ref-h;compare(v,t[name])
     row=intervals.loc[name];compare(row['mean'],v.mean())
     compare(row[['lo','hi']].values,np.percentile(v[ix].mean(1),[2.5,97.5]))
     assert row.down==(v>1e-12).sum()
    compare(t.interaction,C(1,0)+C(0,1)-C(1,1)-C(0,0))
print('PASS, 960 rows, 240 SBR values and 128 intervals. Maximum discrepancy',max(err))
