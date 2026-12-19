"""Bidirectional propagation of adjacent single differential HD-EMG. No coherence inputs."""
import numpy as np
def direction(y,pitch,fs=2048):
 # y = ordered monopolar contacts x time; missing contacts are NaN.
 n=y.shape[-1];x=np.diff(y,axis=0)
 good=np.isfinite(x).all(1)
 x[~good]=0
 x-=x.mean(1,keepdims=True)
 norms=np.sqrt(np.sum(x*x,axis=1))
 good &= norms>0
 x/=np.where(good,norms,1)[:,None]
 a,b=x[:-1],x[1:]
 # contrasts of normalized correlations at positive vs negative lags
 delays=np.arange(max(1,round(fs*pitch/6000)),round(fs*pitch/3000)+1)
 c=np.array([np.einsum('ij,ij->i',a[:,:-j],b[:,j:]) for j in delays])
 r=np.array([np.einsum('ij,ij->i',b[:,:-j],a[:,j:]) for j in delays])
 d=(c-r).mean(0)
 d[~(good[:-1]&good[1:])]=np.nan
 return np.r_[np.nan,d,np.nan]
def score(d,pitch):
 # outward directions at 4-16 mm. Fixed denominator penalizes missing evidence.
 span=16//pitch;idx=np.arange(1,span+1)
 weights=np.exp(-.5*((idx*pitch-8)/7)**2);weights/=weights.sum()
 scores=[]
 for k in range(2,len(d)-2):
  sides=[]
  for sign in [-1,1]:
   loc=k+sign*idx
   vals=np.where((loc>=0)&(loc<len(d)),d[loc.clip(0,len(d)-1)]*sign,np.nan)
   sides.append(np.nansum(weights*vals))
  l,r=sides
  scores.append([.5*(l+r)-.25*abs(l-r),k,l,r])
 return np.asarray(scores)
def pick(y,pitch,fs=2048):
 y=np.asarray(y,dtype=float)
 if y.ndim!=2 or y.shape[0]!=13 or pitch not in [4,8] or fs!=2048 or y.shape[1]<2048:
  raise ValueError('Use 13 contacts at 2048 Hz for at least 1 s with 4 or 8 mm pitch')
 est=[]
 for z in [y,y[:,:y.shape[1]//2],y[:,y.shape[1]//2:]]:
  d=direction(z,pitch,fs);scores=score(d,pitch)
  best=scores[scores[:,0].argmax()]
  est.append(best)
 a,b,c=est
 accept=(min(a[2],a[3],b[2],b[3],c[2],c[3])>=.06 and abs(b[1]-c[1])<=1)
 return dict(line=int(a[1]),eligible=bool(accept),strength=a[0],left=a[2],right=a[3],first=int(b[1]),last=int(c[1]))

