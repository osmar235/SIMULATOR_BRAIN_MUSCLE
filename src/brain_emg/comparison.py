"""Fourier band statistic on a selectable common interior; no p-values."""
import numpy as np
from scipy import signal

def fourier_band_coherence(source,readout,*,conditioning=None,fs=1000,band_hz=(5,10),start_s=0,stop_s=None):
    """One-second Hann epochs, ordinary or partial magnitude-squared coherence.

    The other original analysis function remains unchanged. This generalized
    helper enables an explicit common time/rate domain for a method comparison.
    """
    x=np.asarray(source,float);y=np.asarray(readout,float)
    if x.ndim!=1 or x.shape!=y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError('aligned finite 1-D signals required')
    if not np.isfinite(fs) or int(fs)!=fs or fs<2:
        raise ValueError('integer sampling rate required')
    fs=int(fs);stop_s=len(x)/fs if stop_s is None else stop_s
    lo,hi=band_hz
    if not (0<lo<=hi<fs/2) or not np.isfinite([start_s,stop_s]).all() or not (0<=start_s<stop_s<=len(x)/fs):
        raise ValueError('invalid band/interval')
    count=stop_s-start_s
    if int(count)!=count or count<3 or int(start_s*fs)!=start_s*fs:
        raise ValueError('at least three complete 1-second epochs required')
    a=int(start_s*fs);b=int(stop_s*fs);N=int(count)
    def fft(q):
        q=np.asarray(q,float)
        if q.shape!=x.shape or not np.isfinite(q).all():
            raise ValueError('conditioning series must be aligned and finite')
        v=q[a:b].reshape(N,fs).copy();v-=v.mean(-1,keepdims=True)
        return np.fft.rfft(v*signal.windows.hann(fs,sym=False),axis=-1)
    X,Y=fft(x),fft(y)
    if conditioning is not None:
        Z=fft(conditioning);power=np.sum(abs(Z)**2,axis=0,keepdims=True)
        if np.any(power[:,1:]==0):
            raise ValueError('zero conditioning power')
        # The DC is excluded from positive-frequency summaries.
        with np.errstate(divide='ignore',invalid='ignore'):
            X=X-Z*np.sum(Z.conj()*X,axis=0,keepdims=True)/power
            Y=Y-Z*np.sum(Z.conj()*Y,axis=0,keepdims=True)/power
    f=np.fft.rfftfreq(fs,1/fs);mask=(f>=lo)&(f<=hi)
    if not mask.any():
        raise ValueError('band has no Fourier bins')
    X=X[:,mask];Y=Y[:,mask]
    den=np.sum(abs(X)**2,axis=0)*np.sum(abs(Y)**2,axis=0)
    if np.any(den<=0):
        raise ValueError('degenerate residual spectra')
    return float((abs(np.sum(X.conj()*Y,axis=0))**2/den).mean())
