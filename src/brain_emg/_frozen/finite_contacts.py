"""C5.29 exploratory finite-fiber + spatial disk contact observation, read-only.

Reuses C5.19 source current law and C5.19/C5.16 frozen geometry priors. No
biological parameter fit; no neural simulation; no modification of legacy code.
Measured 20-mm intercontact spacing / 5-mm disk radius are nominal dimensions,
not a validated anatomical alignment or modeled electrode-electrolyte impedance.
"""
from __future__ import annotations
from dataclasses import replace
from functools import lru_cache
import numpy as np
from scipy.signal import butter, sosfiltfilt, iirnotch, filtfilt
from .finite_fiber import (FiniteFiberConfig,validate,
    finite_fiber_membrane_currents,c516_mu_fibers,one_mu_kernel)

FS = 20000
TRACE_N = 1501
SPACING_M = .020
RADIUS_M = .005


def disk_nodes(radius_m, rings=4, angular=16):
    if not np.isfinite(radius_m) or radius_m < 0 or radius_m > .01:
        raise ValueError('Invalid contact disk radius')
    if not isinstance(rings,int) or isinstance(rings,bool) or not 1<=rings<=8:
        raise ValueError('Invalid radial ring count')
    if not isinstance(angular,int) or isinstance(angular,bool) or not 4<=angular<=64:
        raise ValueError('Invalid angular node count')
    if radius_m == 0: return np.zeros((1,2))
    return np.array([(radius_m*np.sqrt((j+.5)/rings)*np.cos(2*np.pi*(k+.5)/angular),
                      radius_m*np.sqrt((j+.5)/rings)*np.sin(2*np.pi*(k+.5)/angular))
                  for j in range(rings) for k in range(angular)],float)


def fiber_source_contact_kernel(x,y,z,velocity,spacing_m,contact_radius_m,cfg,
                                rings=4,angular=16):
    validate(cfg)
    if not (np.isfinite([x,y,z,velocity,spacing_m,contact_radius_m]).all()
            and z>0 and .5<=velocity<=15 and .001<=spacing_m<=.030):
        raise ValueError('Invalid fiber geometry')
    if 2*contact_radius_m>spacing_m:
        raise ValueError('Contact disks overlap')
    nodes=disk_nodes(contact_radius_m,rings,angular)
    n=int(np.ceil((cfg.half_length_m+cfg.current_tail_mm*.001)/velocity*cfg.fs_hz))+2
    time=np.arange(n)/cfg.fs_hz
    s,cur=finite_fiber_membrane_currents(time,velocity,cfg)
    out=np.zeros((2,n),float)
    for sign in (-1.,1.):
        ys=y+sign*s
        for j,cy in enumerate((-spacing_m/2,spacing_m/2)):
            dx=x-nodes[:,0][None,:]
            dy=ys[:,None]-(cy+nodes[:,1][None,:])
            dist=np.sqrt(dx*dx+dy*dy+z*z)
            spatial=np.mean(1./(2*np.pi*cfg.extracellular_conductivity_s_per_m*dist),axis=1)
            out[j] += cur @ spatial
    if not np.isfinite(out).all(): raise RuntimeError('Nonfinite electrode waveform')
    return out


def mu_source_contact_kernel(mu_id,spacing_m=SPACING_M,radius_m=RADIUS_M,
                             cfg=FiniteFiberConfig(fs_hz=FS,spatial_step_m=.00025),
                             n_fibers=12,rings=4,angular=16):
    if not isinstance(mu_id,(int,np.integer)) or isinstance(mu_id,(bool,np.bool_)) or not 0<=mu_id<72:
        raise ValueError('Invalid motor unit ID')
    g=c516_mu_fibers(int(mu_id),n_fibers,cfg.geometry_seed)
    kernels=[fiber_source_contact_kernel(*p,spacing_m,radius_m,cfg,rings,angular) for p in g]
    n=max(a.shape[1] for a in kernels)
    out=np.zeros((2,n))
    for a in kernels:out[:,:a.shape[1]]+=a
    return out


def clip_event_to_frame(kernel, pre_ms=30., fs=FS):
    """Frames an action-potential event in a 30-ms pre/45-ms post 75-ms window."""
    k=np.asarray(kernel,float)
    if k.ndim != 1 or len(k)<3 or not np.isfinite(k).all():
        raise ValueError('Expected one-dimensional finite event')
    start=round(pre_ms*.001*fs)
    out=np.zeros(TRACE_N,float)
    if start+len(k)>TRACE_N: raise ValueError('Event exceeds 75-ms template frame')
    out[start:start+len(k)]=k
    return out


def filtered_frame(kernel, filter_order=4, notch=False,fs=FS):
    """Filter 1.0s padded template then crop to avoid 75-ms filter-edge artifact.

    This is a sensitivity family, NOT exact measured instrument transfer function.
    Published MATLAB original's exact processing is not asserted reproduced.
    """
    if filter_order not in (2,4,6) or not isinstance(notch,bool):
        raise ValueError('Choose predefined Butterworth filter order and notch flag')
    k=np.asarray(kernel,float)
    if k.ndim!=1 or not np.isfinite(k).all() or not len(k):raise ValueError('Invalid source event')
    # Event starts 0.30 s into 1.0 s centered reference; 30 ms before event.
    n=fs; event_start=round(.30*fs)
    if event_start+len(k)>=n-round(.15*fs):raise ValueError('Event too long')
    x=np.zeros(n,float)
    x[event_start:event_start+len(k)]=k
    sos=butter(filter_order,[20,1000],fs=fs,btype='bandpass',output='sos')
    y=sosfiltfilt(sos,x)
    if notch:
        for f in (60,180,300,420,540,660,780,900):
            # Q=30 is illustrative. Published notch bandwidth not verified.
            b,a=iirnotch(f,30,fs)
            y=filtfilt(b,a,y)
    start=event_start-round(.030*fs)
    out=y[start:start+TRACE_N]
    if out.size!=TRACE_N or not np.isfinite(out).all():raise RuntimeError('Filter output invalid')
    return out


def relative_error(x,y):
    a=np.asarray(x,float);b=np.asarray(y,float)
    if a.shape!=b.shape:raise ValueError('Shapes differ')
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),np.finfo(float).tiny))


def check_c519_kernel_unchanged(ref_kernel):
    """Exact legacy C5.19 source regression with C5.29 point-contact implementation."""
    cfg=FiniteFiberConfig(fs_hz=5000.,spatial_step_m=.00025,geometry_seed=16065)
    k0=mu_source_contact_kernel(2,spacing_m=.008,radius_m=0.,cfg=cfg)
    # Cross-check against original C5.19 one_mu_kernel, then true archived result.
    gold=one_mu_kernel(2,cfg,spacing_m=.008,n_fibers=12)
    err0=relative_error(k0,gold)
    err1=relative_error(k0,ref_kernel)
    if err0>1e-11 or err1>1e-11:
        raise RuntimeError(f'C5.19 point-contact regression failed: {err0=} {err1=}')
    return err0,err1
