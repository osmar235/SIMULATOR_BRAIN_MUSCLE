"""Surface-pair metrics. Calibration is restricted to the archived designs."""
from importlib.resources import files
import numpy as np
from scipy import fft, ndimage, signal
from .recording import pair, BANDS, _bp, PAIRS, REPRESENTATIONS

WINDOWS = (4.5, 9, 18, 48, 108)
TASK_METHODS = ("fourier", "fixed_morlet", "morlet6", "local", "area_fraction")


def _signals(x, y):
    a = np.asarray([x, y], dtype=float)
    if a.ndim != 2 or a.shape[1] < 2 or not np.isfinite(a).all():
        raise ValueError("Need two aligned finite vectors")
    if (np.ptp(a, axis=1) == 0).any():
        raise ValueError("Coherence is undefined for constant signals")
    return a


def _bins(band):
    lo,hi = BANDS[band] if isinstance(band,str) and band in BANDS else band
    if not (0 < lo < hi <= 250) or int(lo)!=lo or int(hi)!=hi:
        raise ValueError("Pass an increasing integer frequency range (upper end excluded)")
    return np.arange(int(lo),int(hi))


def _spectrum(x, fs, bins):
    starts = list(range(0,len(x)-fs+1,fs))
    if len(x) == 4.5*fs:
        starts.append(len(x)-fs)
    elif len(x)%fs:
        raise ValueError("Use whole seconds or the archived 4.5 s interval")
    if len(starts)<2:
        raise ValueError("At least two epochs are required")
    a = np.stack([x[j:j+fs] for j in starts])
    return np.fft.rfft((a-a.mean(-1,keepdims=True))*signal.windows.hann(fs,sym=False))[:,bins]


def fourier(x, y, *, fs=500, band="beta", details=False):
    """One-second demeaned Hann epochs. Return mean MSC or bins and spectra."""
    a,b = _signals(x,y)
    f = _bins(band)
    if not isinstance(fs,(int,np.integer)) or fs <= 2*f.max():
        raise ValueError("Check sampling rate and frequency limits")
    u,v = [_spectrum(z,fs,f) for z in (a,b)]
    den = np.linalg.norm(u,axis=0)*np.linalg.norm(v,axis=0)
    if (den == 0).any():
        raise ValueError("No power in a selected bin")
    c = (u.conj()*v).sum(0)/den
    msc = np.clip(abs(c)**2,0,1)
    if details:
        return {"hz": f,"msc":msc,"imaginary_squared":c.imag**2,
                "phase_rad":np.angle(c),"mean":float(msc.mean())}
    return float(msc.mean())


def envelope(x, *, method="hilbert", band="beta", width_ms=250):
    """500 Hz input. Filter first, then centered analytic magnitude or moving RMS."""
    y = np.asarray(x,dtype=float)
    n = round(width_ms*.5)
    if y.ndim!=1 or not np.isfinite(y).all() or not 1 <= n < y.size or n%2==0:
        raise ValueError("Choose a centered odd sample count shorter than the recording")
    f = _bins(band)
    y = _bp(y,f[0],f[-1]+1,500)
    if method=="hilbert":
        return ndimage.uniform_filter1d(abs(signal.hilbert(y)),size=n)
    if method=="rms":
        return np.sqrt(np.maximum(0.,ndimage.uniform_filter1d(y*y,size=n)))
    raise ValueError("Choose hilbert or rms")


def _interval(length, start, seconds):
    a,b = round(500*start),round(500*(start+seconds))
    if not 0 <= a < b <= length:
        raise ValueError("Analysis interval outside recording")
    return slice(a,b)


def processing(rec, modality, representation, *, start=5, seconds=108, donor=None):
    """Reproduce the descriptive beta-processing check in Supplementary Table 16."""
    x,y = pair(rec,modality,representation,donor=donor)
    sl = _interval(len(x),start,seconds)
    out = {"MSC":fourier(x[sl],y[sl])}
    if modality=="EEG_EMG":
        out["EEG_band_MSC"] = fourier(_bp(x,13,30,500)[sl],y[sl])
    for name in ("hilbert","rms"):
        a,b = _signals(*(envelope(z,method=name)[sl] for z in (x,y)))
        out[name] = float(np.corrcoef(a,b)[0,1])
    return out


def _local(x, y, band):
    """Band-limited evaluation of the original Morlet-6 scale grid and smoother."""
    bins = _bins(band)
    dt,dj = 1/500,1/8
    factor = 4*np.pi/(6+np.sqrt(38))
    scales = dt*2**(np.arange(1+int(np.ceil(np.log2(1/(factor*dt*4))/dj)))*dj)
    freq = 1/(factor*scales)
    left = np.searchsorted(freq[::-1],bins[0])-1
    right = np.searchsorted(freq[::-1],bins[-1],side="right")+1
    if left<2 or right>len(freq)-2:
        raise ValueError("Insufficient scale coverage")
    ids = slice(len(freq)-right,len(freq)-left)
    hz = freq[ids]
    s = scales[ids.start-2:ids.stop+2,None]
    n=len(x)
    nfft=1<<(n-1).bit_length()
    omega=2*np.pi*fft.fftfreq(nfft,dt)
    mother=(s*omega[1]*nfft)**.5*np.pi**(-.25)*np.exp(-.5*(s*omega-6)**2)
    gaussian=np.exp(-.5*(s*omega)**2)
    kernel=np.array([.4,1,1,1,.4])[:,None]/3.8
    def cwt(v):
        return fft.ifft(fft.fft(v-v.mean(),nfft)*mother)[:,:n]
    def smooth(v):
        w=fft.ifft(fft.fft(v/s,nfft)*gaussian)[:,500:n-500]
        return signal.convolve2d(w,kernel,mode="valid")
    a,b=cwt(x),cwt(y)
    den=smooth(abs(a)**2).real*smooth(abs(b)**2).real
    if np.any(den<=0):
        raise ValueError("Local coherence undefined where power vanishes")
    r=np.clip(abs(smooth(a*b.conj()))**2/den,0,1)
    return hz,r


def _cuts(modality,rep,band,seconds,gain,hz):
    if seconds not in WINDOWS or band not in ("alpha","beta") or gain not in (1,.975,.95):
        raise ValueError("No archived calibration for this design")
    size=seconds+2
    key=f"{modality}_{band}_{size:g}"
    with np.load(files("brain_emg").joinpath("data/cuts.npz")) as z:
        if not np.allclose(hz,z[key+"_hz"],atol=1e-10,rtol=0):
            raise ValueError("Calibration frequency grid mismatch")
        return z[key][(1,.975,.95).index(gain),REPRESENTATIONS.index(rep)]


def _summary(hz,r,band,cut):
    f=_bins(band)
    mean=np.interp(f,hz[::-1],r.mean(1)[::-1]).mean()
    ans={"wavelet_mean":float(mean)}
    if cut is not None:
        mask=(hz>=f[0]) & (hz<f[-1]+1)
        exceed=(r[mask]>cut[mask,None])
        ans.update(area=float(exceed.sum(0).mean()),area_fraction=float(exceed.mean()))
    return ans


def compare(rec, modality, representation, *, band="beta", seconds=18, start=5, donor=None,
            calibration="auto"):
    """Hann and mean local Morlet MSC, plus archived calibrated area when applicable."""
    if band not in BANDS or calibration not in ("auto","required","off"):
        raise ValueError("Unknown band or calibration choice")
    x,y=pair(rec,modality,representation,donor=donor)
    segment=_interval(len(x),start,seconds)
    window=_interval(len(x),start-1,seconds+2)
    out={"fourier":fourier(x[segment],y[segment],band=band)}
    meta=rec["metadata"]
    gain=meta["gain"]
    def eligible(m):
        return (m["duration_s"]==120 and m["configuration"]["name"]=="benchmark_c216"
                and m["event"] is None and m["target"]=="joint" and m["tone_hz"] is None
                and m["condition"]=="both" and m["background_scale"]==1)
    valid=(eligible(meta) and start==5 and seconds in WINDOWS and band in ("alpha","beta")
           and (gain==1 or (gain in (.975,.95) and meta["band"]==band and donor is None))
           and (donor is None or (eligible(donor["metadata"]) and donor["metadata"]["gain"]==1)))
    if calibration=="required" and not valid:
        raise ValueError("No compatible empirical thresholds. See docs/PROTOCOLS.md.")
    hz,r=_local(x[window],y[window],band)
    cut=_cuts(modality,representation,band,seconds,gain,hz) if valid and calibration!="off" else None
    out.update(_summary(hz,r,band,cut))
    return out


def _trial_products(x,y,idx):
    """Return sums of powers and complex products, before normalization."""
    f=np.arange(13,30)
    sigma=6/(2*np.pi*f)
    fixed=.18806319519685974
    half=int(np.ceil(6*max(fixed,max(sigma))*500))
    t=np.arange(-half,half+1)
    hann=np.zeros(len(t))
    hann[(t>=-250)&(t<250)]=signal.windows.hann(500,sym=False)
    def gauss(s):
        return np.exp(-.5*(t/(500*s))**2)*(abs(t)<=np.ceil(6*500*s))
    w=np.array([[hann]*len(f),[gauss(fixed)]*len(f),[gauss(s) for s in sigma]])
    w/=w.sum(-1,keepdims=True)
    bank=w*np.exp(-2j*np.pi*f[:,None]*t/500)
    def coeff(a):
        u=np.pad(a-a.mean(),(half,half),mode="reflect")
        frames=np.lib.stride_tricks.sliding_window_view(u,len(t))[::25][idx]
        return bank@np.ascontiguousarray(frames).T
    a,b=coeff(x),coeff(y)
    return np.stack([(abs(a)**2).sum(-1),(abs(b)**2).sum(-1),(a.conj()*b).sum(-1)])


def task_scores(trials):
    """Pool complex spectra across independent EEG–interference EMG trials.

    The two local measures are averaged across trials. No decision cutoff is
    inferred from evaluation trials. Pass an iterator to bound memory.
    """
    products=[0,0]
    local=[np.zeros(2),np.zeros(2)]
    seen=set()
    design=None
    for rec in trials:
        m=rec["metadata"]
        if ("index" not in m or m["seed"] in seen or m["duration_s"]!=24 or
            m["event"] is None or m["event"][0]!=15 or m["event"][1] not in (2,5)):
            raise ValueError("Use unique task trials from trial()")
        seen.add(m["seed"])
        d=int(m["event"][1])
        if design is None:
            design=(d,m["gain"])
        if design!=(d,m["gain"]):
            raise ValueError("Pool only a single duration and gain")
        x,y=pair(rec,"EEG_EMG","interference")
        hz,r=_local(x,y,"beta")
        cut=_cuts("EEG_EMG","interference","beta",108,1,hz)
        for j,t in enumerate((10-d,15)):
            products[j]+=_trial_products(x,y,slice(20*t,20*(t+d)))
            v=_summary(hz,r[:,(t-1)*500:(t-1+d)*500],"beta",cut)
            local[j]+=[v["wavelet_mean"],v["area_fraction"]]
    if not seen:
        raise ValueError("At least one trial required")
    def summarize(i):
        a,b,c=products[i]
        return np.r_[(abs(c)**2/(a.real*b.real)).mean(-1), local[i]/len(seen)]
    before,event=summarize(0),summarize(1)
    ans={"trials":len(seen)}
    for name,v in (("before",before),("event",event),("difference",event-before)):
        ans[name]=dict(zip(TASK_METHODS,map(float,v)))
    return ans

