"""C5.19: conservative finite-fiber currents derived from a Rosenfalck-type IAP.

Source mechanics ONLY. Discrete axial-current differences produce a zero-net-current
membrane-source array (A per segment) at every timestep. Inactive outside the
finite fiber, with terminal contributions from the no-axial-current boundary.
This is a literature-motivated phenomenological IAP, not an excitable-membrane PDE.
No substitution into published code; NOT a validated anatomical FDI/ADM model.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import ceil, pi
import numpy as np

@dataclass(frozen=True)
class FiniteFiberConfig:
    fs_hz: float = 5000.
    half_length_m: float = .025  # engineering assumption, one side of NMJ
    spatial_step_m: float = .0005
    intracellular_conductivity_s_per_m: float = .7  # exploratory, not measured
    fiber_radius_m: float = 30e-6  # exploratory, not measured
    extracellular_conductivity_s_per_m: float = .25  # unchanged C5.16 engineering
    current_tail_mm: float = 20.  # stop kernel after tail has left the semi-fiber
    geometry_seed: int = 16065

def validate(cfg: FiniteFiberConfig):
    if not isinstance(cfg,FiniteFiberConfig): raise TypeError('FiniteFiberConfig required')
    vals=(cfg.fs_hz,cfg.half_length_m,cfg.spatial_step_m,cfg.intracellular_conductivity_s_per_m,
          cfg.fiber_radius_m,cfg.extracellular_conductivity_s_per_m,cfg.current_tail_mm)
    if not all(np.isfinite(v) and v>0 for v in vals):raise ValueError('Parameters must be finite and positive')
    if (not 1000<=cfg.fs_hz<=50000 or not .005<=cfg.half_length_m<=.2 or
        not .00005<=cfg.spatial_step_m<=.002 or
        not .05<=cfg.intracellular_conductivity_s_per_m<=5 or
        not 5e-6<=cfg.fiber_radius_m<=100e-6 or
        not .01<=cfg.extracellular_conductivity_s_per_m<=10 or
        not 10<=cfg.current_tail_mm<=40):raise ValueError('Parameter outside controlled engineering range')
    n=cfg.half_length_m/cfg.spatial_step_m
    if abs(n-round(n))>1e-9 or round(n)<5:raise ValueError('Spatial step must partition half length exactly')
    if not isinstance(cfg.geometry_seed,int) or isinstance(cfg.geometry_seed,bool) or cfg.geometry_seed<0:
        raise ValueError('Invalid geometry seed')
    return cfg

def rosenfalck_iap_v(q_m):
    """Vrest=-90mV; V(q)= -90+96*q_mm**3*exp(-q_mm) mV for q>0.

    q is distance BEHIND the AP front, in meters. Literature IAP shape is
    phenomenological, not inferred from the user's experimental dataset.
    """
    q=np.asarray(q_m,dtype=float)
    if not np.isfinite(q).all():raise ValueError('Nonfinite traveling coordinate')
    z=np.maximum(q*1000.,0.)
    bump=np.where(q>0,96.*z*z*z*np.exp(-z)*1e-3,0.)
    return -0.090+bump

def finite_fiber_membrane_currents(time_s,velocity_m_s,cfg=FiniteFiberConfig()):
    """Two branches sampled at centers s_j of each half fiber.

    Axial current F_j = -sigma_i*pi*r^2*(Vm[j+1]-Vm[j])/ds (A)
    outward membrane current q_j = F_{j-1}-F_j, with F_-1=F_{N-1}=0.
    Thus sum_j q_j = 0 per branch/time to floating point precision, even
    as the AP enters at the motor endplate and extinguishes at the tendon.
    This implements a conservative discrete *core-conductor approximation*.
    """
    validate(cfg)
    t=np.asarray(time_s,float)
    if t.ndim!=1 or len(t)<2 or not np.isfinite(t).all() or np.any(t<0) or np.any(np.diff(t)<=0):
        raise ValueError('Require strictly increasing nonnegative time samples')
    if not np.isfinite(velocity_m_s) or not 0.5<=velocity_m_s<=15:
        raise ValueError('Invalid conduction velocity')
    n=int(round(cfg.half_length_m/cfg.spatial_step_m))
    s=(np.arange(n)+.5)*cfg.spatial_step_m
    coord=velocity_m_s*t[:,None]-s[None,:]
    vm=rosenfalck_iap_v(coord)
    # axial flux across N-1 internal compartment faces
    f=-cfg.intracellular_conductivity_s_per_m*pi*cfg.fiber_radius_m**2 * np.diff(vm,axis=1)/cfg.spatial_step_m
    cur=np.empty_like(vm)
    cur[:,0]=-f[:,0]
    cur[:,1:-1]=f[:,:-1]-f[:,1:]
    cur[:,-1]=f[:,-1]
    # use the same currents on two branches, opposite positions relative to NMJ
    assert cur.shape==(len(t),n)
    return s,cur

def finite_fiber_kernel(center_x_m,endplate_y_m,depth_m,velocity_m_s,
                        spacing_m=.008,cfg=FiniteFiberConfig()):
    """Zero-area bipolar half-space potential from both finite source branches.

    Quasi-static isotropic insulating halfspace surface Green=1/(2*pi*sigma*r),
    summed over segment currents, no 1mm ad-hoc spatial regularization.
    Numerical discretization and biological assumptions are explicit.
    Returns (2, samples) contact potentials in volts for ONE spike event.
    """
    validate(cfg)
    nums=(center_x_m,endplate_y_m,depth_m,velocity_m_s,spacing_m)
    if not all(np.isfinite(v) for v in nums) or depth_m<=0 or not .001<=spacing_m<=.03:
        raise ValueError('Invalid fiber or contact geometry')
    n=int(ceil((cfg.half_length_m+cfg.current_tail_mm*.001)/velocity_m_s*cfg.fs_hz))+2
    time=np.arange(n)/cfg.fs_hz
    s,cur=finite_fiber_membrane_currents(time,velocity_m_s,cfg)
    out=np.zeros((2,n),float)
    for sign in (-1.,1.):
        y=endplate_y_m+sign*s
        for index,y_contact in enumerate((-spacing_m/2,spacing_m/2)):
            dist=np.sqrt(center_x_m**2+(y-y_contact)**2+depth_m**2)
            potential=np.dot(cur,1./(2*pi*cfg.extracellular_conductivity_s_per_m*dist))
            out[index]+=potential
    if not np.isfinite(out).all():raise RuntimeError('Nonfinite source kernel')
    return out

def c516_mu_fibers(mu_id,n_fibers=12,geometry_seed=16065):
    """Exact geometry draw order of the C5.16 12-fiber engineering prior."""
    if not isinstance(mu_id,(int,np.integer)) or mu_id<0 or mu_id>=100000:
        raise ValueError('Invalid MU ID')
    if not isinstance(n_fibers,int) or not 1<=n_fibers<=1000:
        raise ValueError('Invalid n_fibers')
    rng=np.random.default_rng(np.random.SeedSequence([int(geometry_seed),int(mu_id)]))
    cx=rng.uniform(-.012,.012);cy=rng.uniform(-.012,.012);z=rng.uniform(.003,.010)
    vals=[]
    for _ in range(n_fibers):
        x=cx+rng.normal(0,.0008);y=cy+rng.normal(0,.0010)
        depth=max(.0015,z+rng.normal(0,.0005));v=rng.uniform(3.,5.)
        vals.append((x,y,depth,v))
    return np.array(vals,float)

def one_mu_kernel(mu_id,cfg=FiniteFiberConfig(),spacing_m=.008,n_fibers=12):
    """Sum of one MU's representative source-level finite-fiber event kernels."""
    g=c516_mu_fibers(mu_id,n_fibers,cfg.geometry_seed)
    kernels=[finite_fiber_kernel(*p,spacing_m=spacing_m,cfg=cfg) for p in g]
    n=max(k.shape[1] for k in kernels)
    pair=np.zeros((2,n),float)
    for k in kernels:pair[:,:k.shape[1]]+=k
    return pair
