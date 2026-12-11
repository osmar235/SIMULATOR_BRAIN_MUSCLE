"""Archived fixed-resolution estimator adapter, without calibration or inference.

Core coefficient/MSC functions are copied unchanged from the executed engine.
No computation is performed on import. See docs/API.md for the fixed domain.
"""
import json
from importlib.resources import files
import numpy as np
from scipy import signal

def bins(f):return np.arange(13,30) if f==20 else np.arange(30,50)

def centers(U):
    c=np.arange(int(U))+.5
    if U==4.5:c=np.r_[c,4.]
    return np.round(500+500*c).astype(int)

def allcenters():return np.r_[centers(108),centers(4.5)[-1]]

def weights():
    m=json.loads(files('brain_emg').joinpath('data/evidence/matching.json').read_text(encoding='utf-8'));sigma=m['gaussian_sigma_s'];half=int(np.ceil(6*sigma*500));lags=np.arange(-half,half+1);w=np.exp(-.5*(lags/(500*sigma))**2)
    h=np.zeros_like(w);ix=(lags>=-250)&(lags<250);h[ix]=signal.windows.hann(500,sym=False)
    return lags,np.array([h/h.sum(),w/w.sum()])

def coefficients(x,frequencies):
    x=x-x.mean();c=allcenters();lags,W=weights();frames=x[c[:,None]+lags[None,:]]
    kernels=W[:,:,None]*np.exp(-2j*np.pi*lags[:,None]*frequencies[None,:]/500)[None,:,:]
    z=np.stack([frames@kernels[i] for i in range(2)])
    # Independent convolution of the Morlet atoms for ALL frequencies.
    K=W[1][None,:]*np.exp(2j*np.pi*frequencies[:,None]*lags[None,:]/500)
    conv=signal.fftconvolve(x[None,:],K,mode='full',axes=-1)[:,c+len(lags)//2].T
    err=float(abs(z[1]-conv).max());scale=float(abs(z[1]).max());rel=err/scale if scale else 0.;assert rel<1e-10,(err,rel)
    return z,err,rel

def msc(x,y,ix):
    a=x[:,ix];b=y[:,ix];cross=np.mean(a.conj()*b,axis=1);xx=np.mean(abs(a)**2,axis=1);yy=np.mean(abs(b)**2,axis=1);den=xx*yy
    assert (den>0).all();v=abs(cross)**2/den;assert np.isfinite(v).all() and v.max()<1+1e-12
    return np.clip(v,0,1)

def matched_band_coherence(left, right, *, frequency_hz, useful_s, scope='focused'):
    """Two method summaries from 120-s 500-Hz signals, no p-values.

    The return order is Hann Fourier, custom fixed-resolution Gaussian-Morlet.
    Source tone must be 20 or 40 Hz. Supported interiors are the archived
    4.5, 9, 18, 48 and 108 seconds. Complete record context is retained.
    """
    if frequency_hz not in (20,40) or useful_s not in (4.5,9,18,48,108):
        raise ValueError('Use the archived 20/40-Hz and duration grid')
    if scope not in ('focused','broad'):
        raise ValueError('scope must be focused or broad')
    x=np.asarray(left,dtype=float);y=np.asarray(right,dtype=float)
    if x.shape!=(60000,) or y.shape!=x.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError('Aligned finite 120-second records at 500 Hz required')
    frequencies=bins(frequency_hz)
    X,_,_=coefficients(x[2000:57000].copy(),frequencies)
    Y,_,_=coefficients(y[2000:57000].copy(),frequencies)
    C=allcenters()
    ix=np.array([int(np.flatnonzero(C==v)[0]) for v in centers(useful_s)])
    values=msc(X,Y,ix)
    mask=(frequencies>=frequency_hz-1)&(frequencies<=frequency_hz+1) if scope=='focused' else np.ones(len(frequencies),bool)
    return {'methods':['Fourier_Hann','Morlet_matched'],
            'coherence':values[:,mask].mean(axis=1),
            'frequency_Hz':frequency_hz,'useful_s':useful_s,
            'scope':scope,'p_values':None}
