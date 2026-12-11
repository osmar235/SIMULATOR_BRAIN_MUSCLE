"""Selected original wavelet functions, unmodified bodies, from EMGSim.
Pinto Neto et al., CMPB, doi:10.1016/j.cmpb.2026.109657.
Software doi:10.5281/zenodo.19703513. See LICENSE_WAVELET_EMGSIM.txt.
Only imports were reduced; no simulation or legacy null generator is included.
"""
import numpy as np
from scipy.signal import convolve2d
try:
    import pycwt as wavelet
except ImportError:
    wavelet = None


def _require_pycwt():
    if wavelet is None:
        raise ImportError(
            "Wavelet analysis requires the optional dependency 'pycwt'. "
            "Install dependencies with: pip install -r requirements.txt"
        )


def smoothwavelet(wave, dt, period, dj, scale):
    """Torrence & Webster / Grinsted smoothing used for wavelet coherence:
    Gaussian along TIME (width proportional to each scale), then a boxcar of
    0.6 octave along SCALE (Morlet).

    v1 bugs fixed here: (i) the boxcar was applied along time
    (kernel[np.newaxis, :]) instead of scale; (ii) np.real() discarded the
    imaginary part of complex inputs (the cross-spectrum).
    """
    wave = np.asarray(wave)
    if wave.ndim != 2:
        raise ValueError("wave must be a 2-D (scale, time) array")
    n = wave.shape[1]
    npad = 2 ** int(np.ceil(np.log2(n)))
    k = np.arange(1, npad//2 + 1) * (2*np.pi/npad)
    k = np.concatenate(([0.], k, -k[-2::-1]))
    k2 = k**2
    snorm = np.asarray(scale, float)/float(dt)
    F = np.exp(-0.5*(snorm[:, None]**2)*k2[None, :])
    twave = np.fft.ifft(F*np.fft.fft(wave, npad, axis=1), axis=1)[:, :n]
    if np.isrealobj(wave):
        twave = twave.real
    dj0 = 0.6
    dj0steps = dj0/(dj*2)
    kernel = np.concatenate(([dj0steps % 1], np.ones(int(2*round(dj0steps)-1)), [dj0steps % 1]))
    kernel /= kernel.sum()
    return convolve2d(twave, kernel[:, np.newaxis], mode="same")


def _wct_from_cwt(X, Y, scales, dt, dj):
    """Squared wavelet coherence from two CWTs on the same grid."""
    sinv = 1.0/scales
    period = None
    sX = smoothwavelet(sinv[:, None]*(np.abs(X)**2), dt, period, dj, scales)
    sY = smoothwavelet(sinv[:, None]*(np.abs(Y)**2), dt, period, dj, scales)
    sWxy = smoothwavelet(sinv[:, None]*(X*np.conj(Y)), dt, period, dj, scales)
    with np.errstate(divide="ignore", invalid="ignore"):
        Rsq = np.abs(sWxy)**2/(sX*sY)
    Rsq = np.clip(np.real(Rsq), 0.0, 1.0)
    Rsq[~np.isfinite(Rsq)] = np.nan
    return Rsq


def compute_cwt_for_coherence(sig, fs, fmax=128.0, dj=1/8, s0=None, J=None, w0=6):
    """Compute and cache the Morlet CWT ingredients used for coherence.

    This public helper lets the V3.3 cross-trial null reuse each trial's CWT
    rather than recomputing the transform for every off-diagonal L/R pairing.
    The returned dictionary is compatible with ``coherence_from_cached_cwts``.
    """
    sig = np.asarray(sig, float)
    if sig.ndim != 1:
        raise ValueError('sig must be a 1-D array')
    dt = 1.0/float(fs)
    if s0 is None:
        s0 = dt
    J = int(round(8/dj)) if J is None else int(J)
    _require_pycwt()
    mother = wavelet.Morlet(w0)
    W, scales, freqs_full, coi, *_ = wavelet.cwt(sig, dt, dj, s0, J, mother)
    fmask = freqs_full <= fmax
    return dict(
        W=W, scales=np.asarray(scales, float), freqs_full=np.asarray(freqs_full, float),
        freqs=np.asarray(freqs_full[fmask], float), period=np.asarray(1.0/freqs_full[fmask], float),
        coi=np.asarray(coi, float), fmask=np.asarray(fmask, bool), dt=float(dt), dj=float(dj),
        s0=float(s0), J=int(J), w0=float(w0), mother=mother, fs=float(fs), fmax=float(fmax),
    )


def coherence_from_cached_cwts(left, right):
    """Squared wavelet coherence from two cached CWT dictionaries.

    The two transforms must use the same time/frequency grid. Returns the same
    core arrays used by ``band_medians``: ``freqs, period, coi, Rsq``.
    """
    for key in ('dt','dj','s0','J','w0','fs'):
        if not np.isclose(left[key], right[key]):
            raise ValueError(f'CWT grids differ ({key})')
    if not np.allclose(left['scales'], right['scales']):
        raise ValueError('CWT scales differ')
    if not np.array_equal(left['fmask'], right['fmask']):
        raise ValueError('CWT frequency masks differ')
    Rsq_full = _wct_from_cwt(left['W'], right['W'], left['scales'], left['dt'], left['dj'])
    m = left['fmask']
    coi = np.minimum(left['coi'], right['coi'])
    return left['freqs'], left['period'], coi, Rsq_full[m, :]


def compute_wavelet_coherence(sig1, sig2, fs, fmax=128.0, dj=1/8, s0=None, J=None, w0=6):
    """Squared Morlet wavelet coherence (Grinsted et al. 2004) of two signals.

    Returns freqs, period, coi, Rsq (n_freqs x n_times, masked to <= fmax),
    dt, dj, s0, J, mother. Defaults (s0 = dt, J = 8/dj) match v1, so the
    frequency grid is unchanged. Use band_medians(Rsq, freqs, period=period,
    coi=coi) to exclude the cone of influence.
    """
    sig1 = np.asarray(sig1, float); sig2 = np.asarray(sig2, float)
    if sig1.ndim != 1 or sig1.shape != sig2.shape:
        raise ValueError('sig1 and sig2 must be equal-length 1-D arrays')
    L = compute_cwt_for_coherence(sig1, fs, fmax=fmax, dj=dj, s0=s0, J=J, w0=w0)
    R = compute_cwt_for_coherence(sig2, fs, fmax=fmax, dj=dj, s0=s0, J=J, w0=w0)
    freqs, period, coi, Rsq = coherence_from_cached_cwts(L, R)
    return freqs, period, coi, Rsq, L['dt'], L['dj'], L['s0'], L['J'], L['mother']
