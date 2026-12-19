from pathlib import Path
import sys,hashlib
R=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError("Use Python without -O")
if len(sys.argv)!=2:sys.exit('Pass the path of a fresh output directory')
P=Path(sys.argv[1]).resolve()
P.mkdir(parents=True,exist_ok=False)
def check(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
sums=R.parent/'SHA256SUMS.txt'
if sums.exists():
    for line in sums.read_text().splitlines():
        h,n=line.split('  ',1)
        assert check(R.parent/n)==h,n
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
import numpy as np,pandas as pd
from scipy.stats import t
from scipy import signal
from scipy.fft import rfft

D=P
rec=R
data=pd.read_csv(R.parent/'inputs/polarity/comparison.csv',float_precision='round_trip').set_index(['pair','arm']).filter(regex='^brainemg_').rename(columns=lambda c:c[9:])
h=np.load(rec/'responses.npy')
H=h@np.exp(-2j*np.pi*np.outer(np.arange(h.shape[1])/5000,np.arange(8,14)))
S=np.where(np.real(H@H.conj().T)<0,-1,1)
assert (S[0]<0).sum()==45 and np.unique(S*S[:,0:1],axis=0).shape[0]==1
np.savetxt(D/'signs.csv',np.c_[np.arange(72),S[0]],fmt='%d',delimiter=',',header='unit_zero_based,sign_relative_to_unit_0',comments='')
def fft(x):
 a=x.astype(np.float64).reshape(60,-1)
 return rfft(signal.detrend(a,axis=1,type='constant')*np.hanning(a.shape[1]+1)[:-1],axis=1)[:,:104]
def msc(y,x):
 num=np.abs((y*x.conj()).sum(axis=0))**2
 den=(np.abs(y)**2).sum(axis=0)*(np.abs(x)**2).sum(axis=0)
 return num/den
summary=[]
curves=[]
for pair in range(1,25):
 with np.load(rec/f'pair{pair:02}.npz') as z:
  F=fft(z['reference'])
  for arm in ['A','B']:
   u,times=z[arm+'_events']
   assert 0<=u.min()<=u.max()<72 and 0<=times.min()<=times.max()<315000
   # Sum separately into each sign group, then combine the same two contributions.
   sums=np.zeros((2,315000+h.shape[1]))
   for i,w in enumerate(h):
    a=times[u==i]
    assert np.all(np.diff(a)>0)
    dest=sums[int(S[0,i]<0)]
    for lag,value in enumerate(w):
        dest[a+lag]+=value
   native=sums[0,:315000]+sums[1,:315000]
   oriented=sums[0,:315000]-sums[1,:315000]
   Y,Z=[fft(q[10000:310000]) for q in (native,oriented)]
   C,E=msc(Y,F),msc(Z,F)
   np.testing.assert_array_equal(C,msc(-Y,F))
   def powers(v):
    p=(abs(v)**2).mean(axis=0)
    return 10*np.log10([p[8:14].sum(),p[98:104].sum()])
   p,q=powers(Y),powers(Z)
   alpha,high=q-p
   d,e=p[0]-p[1],q[0]-q[1]
   c,f=C[8:14].mean(),E[8:14].mean()
   vals=dict(D=d,aligned_D=e,gain=e-d,MSC=c,aligned_MSC=f,delta=f-c)
   err=max(abs(data.loc[(pair,arm),k]-v) for k,v in vals.items())
   assert err<1e-9,(err,pair,arm)
   summary.append(dict(seed=700+pair,arm=arm,events=len(times),alpha_dB=alpha,high_dB=high,delta_D_dB=alpha-high,delta_MSC=f-c,observer_error=err))
   for freq in range(1,104):
    curves.append([pair+700,arm,freq,C[freq],E[freq]])
 print('Checked',700+pair,flush=True)
dec=pd.DataFrame(summary)
dec.to_csv(D/'power_components.csv',index=False)
pd.DataFrame(curves,columns=['seed','arm','Hz','native','oriented']).to_csv(D/'spectra.csv',index=False)

pd.testing.assert_frame_equal(pd.read_csv(P/'spectra.csv'),pd.read_csv(R.parent/'inputs/polarity/spectra.csv'),atol=1e-10,rtol=1e-9)
print('Saved alpha spectra verified',dec.observer_error.max())
