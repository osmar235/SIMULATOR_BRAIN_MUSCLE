"""Simulated motor-unit and surface observations, independent of scalp processing."""
from importlib.resources import files
import math
import numpy as np
from numba import njit
from scipy import signal
from ._frozen.finite_contacts import disk_nodes
from ._frozen.finite_fiber import FiniteFiberConfig, finite_fiber_membrane_currents
from ._frozen import kernels
from .simulation import preset, EPS
from .recording import _bp, _integer
from .sources import generate_sources

# Matched spatial operating points, distinct from the four unmodified public presets.
SPATIAL = {
    "gain": (2.5516846806653803, .1760779709117909, .2901797411256795),
    "adapt": (2.709385837583049, 3.7255493194639495, .3284718083156308),
}


def _spikes(sp):
    sp=np.asarray(sp)
    if sp.ndim!=2 or sp.shape[0]!=72 or sp.shape[1]<15000 or sp.shape[1]%5000 or not np.isin(sp,[0,1]).all():
        raise ValueError("Need 72 binary trains sampled at 5 kHz with 1 s prehistory")
    return sp


def unit_statistics(sp):
    """Cumulative discharges in 1 ms bins, rates and sample CV of ISIs."""
    x=_spikes(sp)[:,5000:]
    hz=x.sum(1)/(x.shape[1]/5000)
    cv=np.full(72,np.nan)
    for i,v in enumerate(x):
        intervals=np.diff(np.flatnonzero(v))
        if len(intervals)>=5:
            cv[i]=intervals.std(ddof=1)/intervals.mean()
    return {"cst_1k":x.reshape(72,-1,5).sum((0,2)), "rate_hz":hz,
            "active":int((hz>0).sum()), "cv_isi":cv}


def _traces(units):
    x=units.sum(axis=0)
    a=np.abs(units).sum(axis=0)
    if a.sum()==0:
        raise ValueError("No muscle activity to measure")
    return dict(interference=x,rectified=abs(x),sum_rectified=a,
                cancellation=float(1-abs(x).sum()/a.sum()))


def contributions(sp, *, retain_units=False, bank="native", invert=()):
    """Fixed 20 mm bank. Rectification before summation is a model-only control."""
    sp=_spikes(sp)
    if bank not in ("native","identical","scaled"):
        raise ValueError("Choose native, identical or scaled templates")
    if any(i not in range(72) for i in invert):
        raise ValueError("Use unit indices 0 to 71")
    a,b=signal.butter(4,180,fs=5000,btype="lowpass")
    units=[]
    with np.load(files("brain_emg").joinpath("data/kernel_bank_a.npz")) as z:
        template=z["20mm_disk5__mu00"]
        for i,row in enumerate(sp):
            h=z[f"20mm_disk5__mu{i:02}"]
            if bank=="identical":
                h=template
            if bank=="scaled":
                h=template*(np.linalg.norm(h)/np.linalg.norm(template))
            if i in invert:
                h=-h
            y=signal.fftconvolve(row.astype(float),h)[:len(row)]
            low=signal.resample_poly(signal.filtfilt(a,b,y)[5000:],1,5)
            units.append(_bp(low,5,180,1000))
    units=np.asarray(units)
    out=_traces(units)
    if retain_units:
        out["units"]=units
    return out


def spatial_pool(index=0, *, family="gain", compensation=.72, realization=1):
    """Generate one of the 48 paired 30 s spatial examples with 1 s prehistory."""
    if _integer(index,"index")>=48 or family not in SPATIAL or realization not in (0,1):
        raise ValueError("Use index 0..47, family gain/adapt and realization 0/1")
    if not 0<=compensation<=1:
        raise ValueError("Compensation is a fraction, independent of MVC")
    seed=int(index)+[41001,42001][realization]
    cfg=preset("c216_research")
    src=generate_sources(seed,30)
    sp=_spatial_raster(seed,src["both_5k"],family,compensation)
    return {"spikes":sp,"m1_1k":_bp(src["m1_e"],1,100,1000),"seed":seed,
            "index":index,"family":family,"compensation":compensation}


def _spatial_raster(seed,command,family,compensation):
    cfg=preset("c216_research")
    level,knob,amp=SPATIAL[family]
    sigma,jump=(knob,.003) if family=="gain" else (.2,knob*.001)
    mu=level+compensation*(cfg["thresholds"]+.0475)/.015
    wave=EPS*level*(amp*command*(2.4/level))
    rng=np.random.default_rng([seed,51007])
    decay=math.exp(-.0002/cfg["tau"])
    sp=np.empty((72,len(wave)),np.uint8)
    for j in range(0,72,6):
        rows=kernels.ou_raw(rng.standard_normal((6,len(wave))),decay,math.sqrt(1-decay**2))
        for k,row in enumerate(rows):
            row-=float(row[5000:].mean())
            row*=cfg["sigma"]/float(np.sqrt(np.mean(row[5000:]**2)))
            row[:]=1.5e-9*(mu[j+k]+wave+row*(sigma/.2))
        sp[j:j+6]=kernels.lif(np.ascontiguousarray(rows.T),np.arange(6),cfg["thresholds"][j:j+6],
            -.08,-.075,1e7,.02,90,float(np.exp(-.0002/.25)),jump)[0]
    return sp


def anatomy(index, *, side="A"):
    """Return fiber x, endplate y, depth (m), velocity (m/s) and half length (m)."""
    if _integer(index,"index")>=48:
        raise ValueError("Choose a spatial anatomy from 0 to 47")
    if side not in ("A","B"):
        raise ValueError("Select side A or B")
    seed=(94001 if side=="A" else 304001)+int(index)
    rng=np.random.default_rng([seed,9026])
    width,depth=rng.uniform(5,16),rng.uniform(5,8)
    half=rng.integers(80,121)/2*.0005
    speed=rng.uniform(3.5,4.5)
    base=np.empty((72,12,4))
    for i,unit in enumerate(base):
        rng=np.random.default_rng([seed,i])
        x,y=rng.uniform(-.012,.012,2)
        z=rng.uniform(.003,.010)
        for fiber in unit:
            fiber[:]=[x+rng.normal(0,.0008),y*width/12+rng.normal(0,.001),
                      max(.0015,z+(depth-6.5)*.001+rng.normal(0,.0005)),speed+rng.uniform(-.5,.5)]
    return base,float(half)


@njit(cache=True)
def _space(axis,x,y,z,nodes,cond):
    out=np.zeros((len(axis),len(nodes)))
    for j in range(len(nodes)):
        for i,t in enumerate(axis):
            v=0.
            for u in nodes[j]:
                d=(x-u[0])**2+z*z
                dy=y-u[1]
                v+=1/math.sqrt(d+(dy+t)**2)+1/math.sqrt(d+(dy-t)**2)
            out[i,j]=v/(2*math.pi*cond*nodes.shape[1])
    return out


def electrode_bank(index=0, *, offset_mm=0., spacing_mm=16., mode="common", transverse_mm=0.):
    """Bipolar potentials of 72 units. Individual/mixed contacts are virtual."""
    base,half=anatomy(index)
    if mode not in ("common","individual","mixed") or not np.isfinite([spacing_mm,offset_mm,transverse_mm]).all() or not 3<=spacing_mm<=30:
        raise ValueError("Select common, individual or mixed geometry and spacing 3..30 mm")
    cfg=FiniteFiberConfig(fs_hz=5000,spatial_step_m=.00025,geometry_seed=94001+int(index),half_length_m=half)
    center=base[:,:,1].mean()
    mirror=np.random.default_rng([16001,index]).permutation(72)<36
    disk=disk_nodes(.0015,4,16)
    h=np.zeros((72,96))
    for i,unit in enumerate(base):
        zero=center if mode=="common" else unit[:,1].mean()
        pos=zero+(-1 if mode=="mixed" and mirror[i] else 1)*offset_mm/1000
        nodes=np.array([disk+[transverse_mm/1000,pos+d] for d in (-spacing_mm/2000,spacing_mm/2000)])
        for x,y,z,speed in unit:
            n=int(np.ceil((half+.020)/speed*5000))+2
            axis,curr=finite_fiber_membrane_currents(np.arange(n)/5000,speed,cfg)
            v=curr@_space(axis,x,y,z,nodes,cfg.extracellular_conductivity_s_per_m)
            h[i,:n]+=v[:,1]-v[:,0]
    return h


def surface(sp, bank, *, start_s=0, seconds=None, retain_units=False, invert=(), equalize=False):
    """Replay 5 kHz discharges through a bipolar bank, or a supplied 72 x 96 bank."""
    sp=_spikes(sp)
    bank=np.asarray(bank,dtype=float)
    if bank.shape!=(72,96) or not np.isfinite(bank).all():
        raise ValueError("Expected finite (72,96) bank at 5 kHz")
    start=5000+round(5000*start_s)
    stop=sp.shape[1] if seconds is None else start+round(5000*seconds)
    if not 5000<=start<stop<=sp.shape[1] or (stop-start)%5:
        raise ValueError("Invalid spatial window")
    h=np.pad(bank,((0,0),(5000,4904)))
    h=_bp(_bp(h,10,500,5000),5,180,5000)[:,2000:8000]
    if any(i not in range(72) for i in invert):
        raise ValueError("Use unit indices 0 to 71")
    h[list(invert)]*=-1
    if equalize:
        norm=np.sqrt((h*h).mean(axis=1,keepdims=True))
        if (norm==0).any():
            raise ValueError("Empty template")
        h/=norm
    u=np.empty((72,(stop-start)//5))
    for i,row in enumerate(sp):
        u[i]=signal.fftconvolve(row.astype(float),h[i])[start+3000:stop+3000:5]
    out=_traces(u)
    if retain_units:
        out["units"]=u
    f=np.fft.rfft(h,n=10000)[:,30:61:2]
    out["alignment"]=float((abs(f.sum(0))/abs(f).sum(0)).mean())
    return out


def spatial_scores(pool, *, offset_mm=0, spacing_mm=16, mode="common", **kwargs):
    """Fig. 4 internal M1 reference. Positive G favors interference EMG."""
    from .measures import fourier
    h=electrode_bank(pool["index"],offset_mm=offset_mm,spacing_mm=spacing_mm,mode=mode)
    y=surface(pool["spikes"],h,start_s=7,seconds=16,**kwargs)
    ans={k:fourier(pool["m1_1k"][7000:23000],y[k],fs=1000,band=(15,31))
         for k in ("interference","rectified","sum_rectified")}
    ans.update(G=ans["interference"]-ans["rectified"],alignment=y["alignment"],cancellation=y["cancellation"])
    return ans

