"""Morlet coherence adapted from the author's published EMGSim toolbox.

Original ordinary-coherence functions are preserved under _vendor. The
partial extension uses a smoothed spectral-matrix Schur complement. Neither
function assigns p-values. Cite doi:10.1016/j.cmpb.2026.109657 and the software
doi:10.5281/zenodo.19703513; see WAVELET_ORIGIN.json and license notices.
"""
import numpy as np

def prepare_wavelet(x, *, fs=1000., fmin=4., fmax=40., dj=1/8, w0=6.):
    """Cache a CWT with a frequency span independent of sampling rate.

    No filtering, tapering, rectification, detrending or inference is applied.
    PyCWT is imported only when wavelet analysis is requested.
    """
    from ._vendor import legacy_wavelet as legacy
    x=np.asarray(x,dtype=float)
    if x.ndim!=1 or len(x)<16 or not np.isfinite(x).all():
        raise ValueError('x must be a finite 1-D series with at least 16 samples')
    if not all(np.isfinite(v) for v in [fs,fmin,fmax,dj,w0]):
        raise ValueError('wavelet parameters must be finite')
    if fs<=0 or not (0<fmin<fmax<=fs/2) or not (0<dj<=.25) or w0!=6:
        raise ValueError('require 0<fmin<fmax<=Nyquist, 0<dj<=0.25 and Morlet w0=6')
    dt=1./fs
    factor=4*np.pi/(w0+np.sqrt(2+w0*w0))
    J=int(np.ceil(np.log2((1./(factor*dt))/fmin)/dj))
    return legacy.compute_cwt_for_coherence(x,fs,fmax=fmax,dj=dj,s0=dt,J=J,w0=w0)

def _check_grid(*items):
    first=items[0]
    for other in items[1:]:
        for key in ['dt','dj','s0','J','w0','fs']:
            if first[key]!=other[key]:
                raise ValueError('CWT grids differ: '+key)
        if first['W'].shape!=other['W'].shape or not np.array_equal(first['scales'],other['scales']) or not np.array_equal(first['fmask'],other['fmask']):
            raise ValueError('CWT time/scale grids differ')

def smoothed_spectrum(left,right):
    """S(W_left * conjugate(W_right) / scale), preserving complex phase."""
    from ._vendor.legacy_wavelet import smoothwavelet
    _check_grid(left,right)
    return smoothwavelet(left['W']*right['W'].conj()/left['scales'][:,None],
        left['dt'],None,left['dj'],left['scales'])

def _result(left,others,coherence):
    coi=np.minimum.reduce([x['coi'] for x in [left,*others]])
    period=left['period']
    return {'freqs':left['freqs'],'period':period,'coi':coi,
            'coherence':coherence,'valid_coi':period[:,None]<=coi[None,:],
            'fs':left['fs'],'dj':left['dj'],'w0':left['w0']}

def coherence_from_cached(left,right):
    from ._vendor.legacy_wavelet import coherence_from_cached_cwts
    _check_grid(left,right)
    _,_,_,coherence=coherence_from_cached_cwts(left,right)
    return _result(left,[right],coherence)

def partial_from_cached(source,other_source,readout,*,rcond=1e-12):
    """Partial local coherence using the same smoother for all cross-spectra.

    At each scale/time, residual cross-power is
    Sxy.z = Sxy - Sxz*conj(Syz)/Szz. Residual auto-powers use the analogous
    Schur complement. Degenerate residuals are NaN, not detections or zeros.
    """
    _check_grid(source,other_source,readout)
    if not np.isfinite(rcond) or not (0<rcond<1):
        raise ValueError('rcond must be in (0,1)')
    xx=smoothed_spectrum(source,source).real
    yy=smoothed_spectrum(readout,readout).real
    zz=smoothed_spectrum(other_source,other_source).real
    xy=smoothed_spectrum(source,readout)
    xz=smoothed_spectrum(source,other_source)
    yz=smoothed_spectrum(readout,other_source)
    with np.errstate(divide='ignore',invalid='ignore'):
        rx=xx-abs(xz)**2/zz
        ry=yy-abs(yz)**2/zz
        cross=xy-xz*yz.conj()/zz
        value=abs(cross)**2/(rx*ry)
    valid=(zz>0)&(rx>rcond*xx)&(ry>rcond*yy)&np.isfinite(value)
    value=np.where(valid,np.clip(value.real,0,1),np.nan)
    return _result(source,[other_source,readout],value[source['fmask']])

def wavelet_coherence(x,y,*,fs=1000.,fmin=4.,fmax=40.,dj=1/8):
    """Ordinary Morlet coherence; output includes explicit COI-valid mask."""
    cfg=dict(fs=fs,fmin=fmin,fmax=fmax,dj=dj)
    return coherence_from_cached(prepare_wavelet(x,**cfg),prepare_wavelet(y,**cfg))

def partial_wavelet_coherence(source,other_source,readout,*,fs=1000.,fmin=4.,fmax=40.,dj=1/8):
    """Condition the other descending source locally; no significance test."""
    cfg=dict(fs=fs,fmin=fmin,fmax=fmax,dj=dj)
    return partial_from_cached(*[prepare_wavelet(x,**cfg) for x in (source,other_source,readout)])

def band_summary(result,*,band_hz,start_s=0.,stop_s=None):
    """Common integer-Hz band average after within-frequency time averaging.

    Uses only the requested interior, requires every used point to be inside
    the cone of influence, and interpolates per-frequency time averages onto
    integer-Hz band bins. This is distinct from the legacy TF-pixel median.
    """
    lo,hi=band_hz;f=np.asarray(result['freqs']);R=np.asarray(result['coherence'])
    if not (0<lo<=hi) or not np.isfinite([lo,hi,start_s]).all():
        raise ValueError('finite positive band and finite nonnegative interval required')
    n=R.shape[1];fs=result['fs'];stop_s=n/fs if stop_s is None else stop_s
    if not np.isfinite(stop_s) or not (0<=start_s<stop_s<=n/fs):
        raise ValueError('invalid summary interval')
    bins=np.arange(np.ceil(lo),np.floor(hi)+1)
    if not len(bins) or f.min()>bins.min() or f.max()<bins.max():
        raise ValueError('CWT does not span requested frequency bins')
    # Retain the bracketing nodes, as interpolation uses them too.
    order=np.argsort(f);f=f[order]
    low=max(0,int(np.searchsorted(f,bins.min()))-1)
    high=min(len(f),int(np.searchsorted(f,bins.max(),side='right'))+1)
    ix=order[low:high];a=int(round(start_s*fs));b=int(round(stop_s*fs))
    values=R[ix,a:b]
    if not values.size or not result['valid_coi'][ix,a:b].all() or not np.isfinite(values).all():
        raise ValueError('summary includes edge-affected or degenerate coefficients')
    per_frequency=values.mean(axis=1)
    return float(np.interp(bins,f[low:high],per_frequency).mean())
