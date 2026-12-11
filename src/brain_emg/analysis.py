"""Fourier statistic only; significance requires separately calibrated nulls."""
import numpy as np
from scipy import signal

def _epochs(x, start_s, seconds):
    x = np.asarray(x,dtype=float)
    start = int(start_s*1000)
    if x.ndim != 1 or not np.isfinite(x).all() or start < 0 or start+seconds*1000 > len(x):
        raise ValueError('Finite aligned 1 kHz traces must cover the selected window')
    a = x[start:start+seconds*1000].reshape(seconds,1000).copy()
    a -= a.mean(-1,keepdims=True)
    return np.fft.rfft(a*signal.windows.hann(1000,sym=False),axis=-1)

def partial_band_coherence(source, other_source, readout, *, band_hz, start_s=4, seconds=20):
    """Mean partial magnitude-squared coherence across inclusive band bins.

    One-second nonoverlapping Hann epochs; frequency-wise complex residuals
    remove the other source from both series. No p-value or detection claim.
    """
    if not isinstance(seconds,int) or isinstance(seconds,bool) or seconds < 3:
        raise ValueError('seconds must be an integer >=3')
    lo,hi = band_hz
    if not (0 < lo <= hi <= 500):
        raise ValueError('band_hz must lie in (0,500] Hz')
    f = np.fft.rfftfreq(1000,.001); mask = (f >= lo)&(f <= hi)
    if not mask.any():
        raise ValueError('band contains no Fourier bins')
    X,Z,Y = [_epochs(x,start_s,seconds)[:,mask] for x in (source,other_source,readout)]
    den = np.sum(abs(Z)**2,axis=0,keepdims=True)
    if np.any(den == 0):
        raise ValueError('conditioning source has zero power')
    def residual(x):
        return x-Z*np.sum(Z.conj()*x,axis=0,keepdims=True)/den
    x,y = residual(X),residual(Y)
    power = np.sum(abs(x)**2,axis=0)*np.sum(abs(y)**2,axis=0)
    if np.any(power <= 0):
        raise ValueError('residual signal has zero power')
    return float((abs(np.sum(x.conj()*y,axis=0))**2/power).mean())
