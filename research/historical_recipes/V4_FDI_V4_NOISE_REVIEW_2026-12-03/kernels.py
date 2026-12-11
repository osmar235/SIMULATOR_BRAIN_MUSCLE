import numpy as np
from numba import njit
@njit(cache=True,fastmath=False)
def ou_raw(eps,a,b):
 out=np.empty_like(eps)
 for i in range(eps.shape[0]):
  out[i,0]=eps[i,0]
  for t in range(1,eps.shape[1]):out[i,t]=a*out[i,t-1]+b*eps[i,t]
 return out
@njit(cache=True,fastmath=False)
def lif(current_T,group,base,reset,rest,Rm,k,min_isi,decay,step):
 n=len(base);L=current_T.shape[0];V=np.full(n,reset);Vth=base.copy();last=np.full(n,-10**9,np.int64);sp=np.zeros((n,L),np.uint8)
 for t in range(L):
  for i in range(n):
   Vth[i]=base[i]+(Vth[i]-base[i])*decay
   refr=(t-last[i])<min_isi;fire=(not refr) and V[i]>=Vth[i]
   nxt=V[i]+k*(-(V[i]-rest)+current_T[t,group[i]]*Rm)
   if refr or fire:nxt=reset
   if fire:sp[i,t]=1;last[i]=t;Vth[i]+=step
   V[i]=nxt
 return sp,V,Vth,L-last
