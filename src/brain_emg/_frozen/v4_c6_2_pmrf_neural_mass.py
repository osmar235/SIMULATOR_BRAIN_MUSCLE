"""C6.2 exploratory independent PMRF two-population stochastic neural mass.

This is a phenomenological E/I neural mass, not identified reticulospinal
neurons, spiking cells, or a physiology-validated PMRF model. No prescribed
oscillation/sine-wave or frequency fitting; stochastic source independent
of existing CST baseline. Kept separate from the spinal and motor-unit model.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np

STATE_OFFSETS = {'tonic': 0.0, 'activated': 0.55}
STATE_IDS = {'tonic': 1, 'activated': 2}

@dataclass(frozen=True)
class PMRFConfig:
    fs_hz: int = 1000
    analyzed_s: int = 10
    warmup_s: int = 5
    tau_e_s: float = 0.022
    tau_i_s: float = 0.015
    tau_noise_s: float = 0.014
    w_ee: float = 7.0
    w_ei: float = 10.0
    w_ie: float = 9.0
    w_ii: float = 2.0
    b_e: float = -0.85
    b_i: float = -1.0
    noise_std_e: float = 0.35
    noise_std_i: float = 0.25


def validate_config(cfg: PMRFConfig) -> None:
    if (cfg.fs_hz != 1000 or cfg.analyzed_s != 10 or cfg.warmup_s != 5):
        raise ValueError('C6.2 contract fixed at 1 kHz, 10 s analyzed, 5 s warmup')
    dt = 1.0 / cfg.fs_hz
    for x in (cfg.tau_e_s,cfg.tau_i_s,cfg.tau_noise_s):
        if not np.isfinite(x) or x <= 3 * dt:
            raise ValueError('Time constants must exceed 3 integration samples')
    for v in (cfg.w_ee,cfg.w_ei,cfg.w_ie,cfg.w_ii,cfg.b_e,cfg.b_i,cfg.noise_std_e,cfg.noise_std_i):
        if not np.isfinite(v):
            raise ValueError('All neural mass constants must be finite')
    if cfg.noise_std_e < 0 or cfg.noise_std_i < 0:
        raise ValueError('Noise amplitudes must be nonnegative')


def logistic(x: float) -> float:
    return float(1.0/(1.0+np.exp(-np.clip(x,-60,60))))


def simulate_pmrf(seed: int, state='tonic', cfg: PMRFConfig = PMRFConfig()):
    """Return full warmup plus analyzed 1 kHz E/I histories.

    Pseudorandom sources keyed solely by PMRF seed, stage and state.  No M1
    or spike arrays passed to this function. Export is not a CST/RST synapse.
    """
    validate_config(cfg)
    if state not in STATE_OFFSETS:
        raise ValueError('state must be tonic or activated')
    if isinstance(seed, bool) or int(seed) != seed or seed < 0:
        raise ValueError('PMRF seed must be a nonnegative integer')
    rng=np.random.default_rng(np.random.SeedSequence([int(seed),6202,STATE_IDS[state]]))
    count=int(cfg.fs_hz * (cfg.warmup_s+cfg.analyzed_s))
    e=np.empty(count,dtype=np.float64); i=np.empty(count,dtype=np.float64)
    e[0]=0.18; i[0]=0.23
    ne=0.0; ni=0.0
    dt=1/cfg.fs_hz
    rho=np.exp(-dt/cfg.tau_noise_s)
    beta=np.sqrt(1.0-rho*rho)
    st=STATE_OFFSETS[state]
    for k in range(1,count):
        ne=rho*ne+beta*rng.normal()*cfg.noise_std_e
        ni=rho*ni+beta*rng.normal()*cfg.noise_std_i
        act_e=logistic(cfg.w_ee*e[k-1]-cfg.w_ei*i[k-1]+cfg.b_e+st+ne)
        act_i=logistic(cfg.w_ie*e[k-1]-cfg.w_ii*i[k-1]+cfg.b_i+ni)
        e[k]=e[k-1]+dt/cfg.tau_e_s*(-e[k-1]+act_e)
        i[k]=i[k-1]+dt/cfg.tau_i_s*(-i[k-1]+act_i)
    w=cfg.warmup_s*cfg.fs_hz
    source=e[w:].copy()
    out={
        'time_s':np.arange(cfg.analyzed_s*cfg.fs_hz,dtype=np.float64)/cfg.fs_hz,
        'e':source,
        'i':i[w:].copy(),
        'rst_source_drive_raw':source.copy(),
        'rst_source_drive_centered':source-source.mean(),
        'prehistory_e':e[w-cfg.fs_hz:w].copy(),
        'prehistory_i':i[w-cfg.fs_hz:w].copy(),
        'warmup_e':e[:w].copy(),
        'warmup_i':i[:w].copy(),
    }
    for key,a in out.items():
        if not np.all(np.isfinite(a)):
            raise RuntimeError('Nonfinite neural history: '+key)
    if np.max(e)>1.0+1e-10 or np.min(e)<-1e-10 or np.max(i)>1+1e-10 or np.min(i)<-1e-10:
        raise RuntimeError('Neural mass out of physical bounded rate state')
    return out
