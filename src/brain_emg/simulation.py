"""Frozen 72-unit LIF and common EMG observer, separated from gate scripts."""
from importlib.resources import files
import json
import math
import numpy as np
from scipy import signal
from ._frozen import kernels

T0 = 2.0222794960174553
EPS = .05/T0

def preset(name):
    """Return a fresh explicit native profile, not a fitted MVC level."""
    if name == 'baseline_v0571':
        return {'name': name, 'tonic': T0, 'sigma': .2, 'tau': .02,
                'thresholds': np.linspace(-.055,-.04,72)}
    if name == 'c216_research':
        d = json.loads(files('brain_emg').joinpath('data/c216_selection.json').read_text())
        c = d['selected']['full']
        return {'name': name, 'tonic': c['tonic'], 'sigma': c['sigma'],
                'tau': c['tau'], 'thresholds': np.array(d['thresholds'])}
    raise ValueError('Choose baseline_v0571 or c216_research explicitly')

def simulate_motor_units(command_5k, *, profile, seed=65, external_tonic=None):
    """Return raster including 1 s prehistory and terminal LIF states.

    external_tonic is an experimental input control, not a change to the
    stored profile. The original fractional shared-drive convention is kept.
    """
    c = preset(profile)
    q = np.asarray(command_5k, dtype=float)
    if q.ndim != 1 or len(q) < 15000 or len(q) % 5000 or not np.isfinite(q).all():
        raise ValueError('command must be finite, at 5 kHz, with 1 s prehistory and >=2 s analyzed')
    if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)) or seed < 0:
        raise ValueError('seed must be a nonnegative integer')
    tonic = c['tonic'] if external_tonic is None else float(external_tonic)
    if not np.isfinite(tonic) or tonic <= 0:
        raise ValueError('tonic must be finite and positive')
    rng = np.random.default_rng(np.random.SeedSequence([int(seed),51007]))
    eps = rng.standard_normal((72,len(q)))
    a = math.exp(-.0002/c['tau']); b = math.sqrt(max(0.,1-a*a))
    x = kernels.ou_raw(eps,a,b)
    del eps
    for j in range(72):
        x[j] -= float(np.mean(x[j,5000:]))
        rms = float(np.sqrt(np.mean(x[j,5000:]**2)))
        x[j] *= c['sigma']/rms
    shared = .05 if tonic == T0 else EPS*tonic
    im = np.empty_like(x)
    for j in range(72):
        mu = tonic+shared*q+x[j]
        im[j] = 1.5e-9*mu
        if j == 0:
            first = mu[5000::5].copy()
    sp,V,Vth,since = kernels.lif(np.ascontiguousarray(im.T),np.arange(72),c['thresholds'],
        -.08,-.075,1e7,.0002/.01,90,float(np.exp(-.0002/.25)),.003)
    return {'spikes': sp, 'final_V': V, 'final_Vth': Vth, 'since': since,
            'mu0_drive': first}

def synthesize_emg(spikes):
    """Use the frozen synthetic A bank, 20 mm differential disk-5 montage.

    Output is observer amplitude, not calibrated human mV. Filtering uses
    the complete trace before removing the motor prehistory.
    """
    sp = np.asarray(spikes)
    if sp.ndim != 2 or sp.shape[0] != 72 or sp.shape[1] < 15000 or sp.shape[1] % 5000:
        raise ValueError('Expected 72 motor units at 5 kHz including 1 s prehistory')
    if not np.isin(sp, [0,1]).all():
        raise ValueError('spikes must be binary')
    high = np.zeros(sp.shape[1],float)
    with np.load(files('brain_emg').joinpath('data/kernel_bank_a.npz')) as bank:
        for j in range(72):
            if np.any(sp[j]):
                high += signal.fftconvolve(sp[j].astype(float),bank[f'20mm_disk5__mu{j:02}'],mode='full')[:len(high)]
    b,a = signal.butter(4,180,fs=5000,btype='lowpass')
    physical = signal.resample_poly(signal.filtfilt(b,a,high)[5000:],1,5)
    sos = signal.butter(4,[5,180],fs=1000,btype='bandpass',output='sos')
    raw = signal.sosfiltfilt(sos,physical)
    return {'emg_physical': physical, 'interference': raw, 'rectified': abs(raw)}

def simulate(*, profile, seed=65, duration_s=30, condition='both', external_tonic=None):
    """Generate population sources, motor units and EMG with explicit preset."""
    from .sources import generate_sources
    if condition not in ['off','m1','pmrf','both']:
        raise ValueError('condition must be off, m1, pmrf or both')
    source = generate_sources(seed,duration_s)
    out = simulate_motor_units(source[condition+'_5k'],profile=profile,seed=seed,
                               external_tonic=external_tonic)
    out.update(synthesize_emg(out['spikes']))
    out.update({'m1_ref': source['m1_ref'], 'pmrf_ref': source['pmrf_ref'],
                'time_s': np.arange(len(out['interference']))/1000})
    return out
