"""Synthetic, finite-fiber conductor for the spatial tone protocol."""
import math
from functools import lru_cache
import numpy as np
from numba import njit
from scipy import signal,fft as ft
from ._frozen.finite_fiber import FiniteFiberConfig,finite_fiber_membrane_currents
from ._frozen.finite_contacts import disk_nodes
from .surface import anatomy
DESIGNS = {name:dict(angle=a,width=w,zones=z,gap=g)
           for name,a,w,z,g in [('FDI',8,50,'two',0),('TA',12,70,'two',12),('original',0,100,'one',0)]}

@njit(cache=True,fastmath=True)
def field(axis,x,y,z,dy,dz,nodes,cond):
 out=np.empty((len(axis),len(nodes)))
 for j in range(len(nodes)):
  for k,t in enumerate(axis):
   zp=(z+t*dz)**2;zm=(z-t*dz)**2
   yp=y+t*dy;ym=y-t*dy
   val=0.
   for m in range(nodes.shape[1]):
    xx=(x-nodes[j,m,0])**2
    val+=1/math.sqrt(xx+(yp-nodes[j,m,1])**2+zp)+1/math.sqrt(xx+(ym-nodes[j,m,1])**2+zm)
   out[k,j]=val/(2*math.pi*cond*nodes.shape[1])
 return out
class Anatomy:
 def __init__(self,i,side):
  self.b,self.h=anatomy(i,side=side)
  self.cent=self.b[:,:,1].mean()
  self.i=i
  self.cfg=cfg=FiniteFiberConfig(fs_hz=5000,spatial_step_m=.00025,geometry_seed=94001+i,half_length_m=self.h)
  self.currents=[]
  for speed in self.b[:,:,3].flat:
   n=math.ceil((self.h+.020)/speed*5000)+2
   assert n<=96
   axis,cur=finite_fiber_membrane_currents(np.arange(n)/5000,speed,cfg)
   self.currents.append(cur)
  self.axis=axis
  self.y=self.b[:,:,1].mean(1)-self.cent
  self.groups=np.where(self.y.argsort().argsort()<36,-1.,1.)
 def coords(self,angle,width,zones,gap):
  b=self.b.copy();y=self.y
  v={'one':y,'two':.006*self.groups+.25*y,'skew':np.where(y<0,.5*y,1.5*y)}[zones]
  v=(v-v.mean())*(width/100*y.std()/v.std())
  b[:,:,1]+=(v-y)[:,None]
  b[:,:,0]+=self.groups[:,None]*.0005*gap
  s=1 if self.i%2==0 else -1
  dz=s*np.minimum(np.sin(np.deg2rad(angle)),(b[:,:,2]-.001)/self.h)
  dy=np.sqrt(1-dz**2)
  assert (b[:,:,2]-abs(dz)*self.h).min()>.000999999
  actual=b[:,:,1].mean(1)
  assert abs(actual.mean()-self.cent)<1e-13 and abs(actual.std()/y.std()-width*.01)<1e-12
  # Histogram intersection in fixed 2 mm bins. Average eight offsets to avoid bin dependence.
  x=b[:,:,0].mean(1)*1000
  overlap=0.
  for shift in np.arange(8)*.25:
   k=np.floor((x+40+shift)/2).astype(int)
   p,q=[np.bincount(k[self.groups==g],minlength=50) for g in [-1,1]]
   overlap+=np.minimum(p,q).sum()/(8*36)
  meta=dict(deg=np.rad2deg(np.arcsin(abs(dz))).mean(),sd=actual.std()*1000,overlap=overlap)
  return b,dy,dz,meta
 def kernel(self,name,full=False,rings=4,ang=16,lateral=0):
  b,dy,dz,meta=self.coords(**DESIGNS[name])
  xy=np.array([(lateral*.001,self.cent+.001*t) for t in (range(-32,33,4) if full else range(-16,17,8))])
  nodes=xy[:,None,:]+disk_nodes(.0015,rings,ang)[None,:,:]
  out=np.zeros((72,len(nodes),96));cond=self.cfg.extracellular_conductivity_s_per_m
  for pos,(x,y,z,speed) in enumerate(b.reshape(-1,4)):
   j,f=divmod(pos,12);cur=self.currents[pos]
   h=field(self.axis,x,y,z,dy[j,f],dz[j,f],nodes,cond)
   out[j,:,:len(cur)]+=(cur@h).T
  return out,meta

@njit(cache=True)
def derive(ev,h,zero):
 # 9 to 119 s. The cropped result spans 10 to 118 s after filter margins.
 y=np.zeros((h.shape[1],550000))
 for ix in ev:
  u=ix//655000;t=ix%655000-45000-zero
  if t<0 or t+h.shape[2]>550000:continue
  for j in range(h.shape[1]):
   for k in range(h.shape[2]):y[j,t+k]+=h[u,j,k]
 return y
@lru_cache(None)
def weights():
 w=np.arange(275001)*2*np.pi/550000
 r=np.ones(len(w))
 for lo,hi in [(10,500),(5,180)]:
  sos=signal.butter(4,[lo,hi],fs=5000,btype='bandpass',output='sos')
  r*=abs(signal.sosfreqz(sos,worN=w)[1])**2
 return r
def emg(ev,h,zero):
 y=derive(ev,h,zero)
 out=np.empty((len(y),108000))
 for k in range(0,len(y),3):
  z=ft.rfft(y[k:k+3],axis=-1)*weights()
  # Exact downsampling by five through folding of the full, filtered spectrum.
  a=z[:,:55001]+z[:,110000:165001]+z[:,220000:275001]+z[:,55000:110001][:,::-1].conj()+z[:,165000:220001][:,::-1].conj()
  out[k:k+3]=ft.irfft(a*.2,axis=-1)[:,1000:109000]
 return out
