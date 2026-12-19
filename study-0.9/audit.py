"""Independent checks using stored, synthetic per-seed observations only."""
import numpy as np,pandas as pd
from pathlib import Path
from scipy.stats import ttest_rel
import re
if not __debug__:raise RuntimeError('Run without -O')
P=Path(__file__).resolve().parent
def get(n):return pd.read_csv(P/'inputs'/(n+'.csv'),float_precision='round_trip')
def table(n,b=1):return pd.read_csv(P/f'tables/TableS{n:02}_{b}.csv')
def close(x,y,tol=1e-11):np.testing.assert_allclose(x,y,atol=tol,rtol=0)
with np.load(P/'inputs/sum.npz') as a:
 close(abs(a['interference']),a['rectified'])
 assert (a['individual']-a['rectified']).min()>-1e-10
d=get('endpoint_by_anatomy')
g=pd.read_csv(P/'source/p22_curves.csv')
for key,x in d.groupby(['model','arm']):
 for offset in [0,12]:
  row=g[(g.model==key[0])&(g.arm==key[1])&(g.mm==offset)]
  close(x['G'+str(offset)].mean(),row.G.item())
print('Figures 3, 4 and S10. Summation control and mean endpoint contrasts verified.')
obs=get('by_seed').query("scope=='band' and seconds==108 and method=='Fourier' and pair!='EEGclean_EMG'")
a=get('archived_tests').query("arm!='EEGclean_EMG' and kind=='attenuation' and method_or_comparison=='Fourier' and condition=='loss5' and effective_s==108")
s=get('direction').query("stim=='beta' and seconds==108 and method=='Fourier' and loss_pct==5 and subset=='all30' and scope=='band'")
for r in a.itertuples():
 x=obs[(obs.pair==r.arm)&(obs.stim==r.band)&(obs.emg==r.readout)]
 assert x.seed.nunique()==len(x)==30
 close((x.base-x.loss5).mean(),r.mean)
 if r.band=='beta':
  for noise,base in [('fixed',x.base),('other',x.sham)]:
   row=s[(s.pair==r.arm)&(s.emg==r.readout)&(s.noise==noise)]
   delta=base-x.loss5
   assert row.down.item()==sum(delta>1e-12) and row.up.item()==sum(delta< -1e-12)
print('Figure 7. Eight mean contrasts and paired direction counts verified.')
events=get('event_by_root')
assert get('event_seeds').seed.nunique()==1200
cols=['duration','trials','method','dose']
expected=get('trials').set_index(cols).sort_index()
means=events.groupby(cols)[['loss','correct','wrong','abstain','alarm','cut','tie','opposite','oriented_change']].mean()
pd.testing.assert_index_equal(expected.index,means.index)
close(means,expected[means.columns])
names=dict(zip(['Fourier','Fixed Morlet','Morlet 6','Local mean','Area'],['Hann','Morlet_fixed','Morlet6','Local','Area']))
for b,dose in [(1,'pm10'),(2,'pm5')]:
 for row in table(12,b).itertuples(index=False,name=None):
  dur=int(row[0][0]);m=names[row[1]]
  close([100*means.loc[(dur,k,m,dose),'loss'] for k in [1,5,10,20,40]],row[2:],.05000001)
out=[]
for r in get('event_contrasts').itertuples():
 x=events.query("duration==@r.duration and method==@r.method and dose=='pm10'").pivot(index='root',columns='trials',values='loss')
 assert len(x)==30
 t,p=ttest_rel(x[5],x[40])
 close([t,p,(x[5]-x[40]).mean()],[r.t,r.p,r.difference])
 out.append([p,r.holm])
p,h=np.array(sorted(out)).T
close(np.minimum(1,np.maximum.accumulate(p*np.arange(10,0,-1))),h)
print('Figure 8. All root means, both S12 blocks and ten Holm contrasts verified.')
series=get('processing')
for row in table(16).itertuples(index=False,name=None):
 pair,measure,paired,donor,diff=row
 key={'MSC':'MSC','Filtered':'EEG_band_MSC','Hilbert':'analytic','RMS':'rms'}[measure]
 arm='EEG_EMG' if pair.startswith('EEG') else 'EMG_EMG'
 rep='R' if 'rA' in pair else 'I'
 x=series.query('arm==@arm and representation==@rep').pivot(index='seed',columns='control',values=key)
 assert len(x)==30
 values=[float(i) for i in re.findall(r'-?\d+\.\d+',diff.replace('−','-'))]
 close([x[0].median(),x[1].median(),*np.quantile(x[0]-x[1],[.5,.25,.75])],[float(paired.replace('−','-')),float(donor.replace('−','-')),*values],.000050001)
print('Figure S14. All 14 rows of S16 verified at displayed precision.')
