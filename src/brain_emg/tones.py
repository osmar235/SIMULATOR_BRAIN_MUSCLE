"""Spatial tone tests. The EEG contains the imposed sinusoid by construction."""
from functools import lru_cache
from importlib.resources import files
import json
import numpy as np
from scipy import signal
from ._grid import Anatomy, emg
from .recording import _bp,_normalize,_background,_integer
from .surface import SPATIAL,_spatial_raster


@lru_cache(maxsize=2)
def _contacts(index,side):
    return Anatomy(index,side).kernel("FDI",full=True)[0][:,2:15].copy()


def tone_pair(index=0, *, frequency=20, family="gain", spacing_mm=16,
              offset_mm=0, center="nominal", condition="actual", compensation=.72,
              templates=None, template_zero=0):
    """Return 108 s at 500 Hz EEG and 1 kHz EMG with 6/9 ms delays.

    Conditions: actual, matched removal from A, matched removal from B,
    independent removal from A or B. For EEG use A as target, for the
    muscle pair B. External templates must have shape (72,13,n) per muscle.
    """
    if _integer(index,"index")>=48 or family not in SPATIAL or frequency not in (10,20,40):
        raise ValueError("Use index 0..47, gain/adapt and 10, 20 or 40 Hz")
    if spacing_mm not in (8,16) or offset_mm not in (-8,0,8) or not 0<=compensation<=1:
        raise ValueError("Use 8 or 16 mm spacing, -8, 0 or 8 mm offset and compensation in [0,1]")
    if condition not in ("actual","remove_A","remove_B","independent_A","independent_B"):
        raise ValueError("Unknown target control")
    if center not in ("nominal","estimated") or (center=="estimated" and compensation!=.72):
        raise ValueError("Use nominal or saved estimates for the 72% setting")
    if templates is None and template_zero!=0:
        raise ValueError("Nonzero alignment index requires external templates")
    seed=180001+10*int(index)
    phase=np.random.default_rng([seed,72001]).uniform(0,2*np.pi)
    w=np.sqrt(json.loads(files("brain_emg").joinpath("data/scalp.json").read_text())["power"])
    bg=_background(seed,64000,60000)
    sine=np.sqrt(2)*np.sin(2*np.pi*frequency*np.arange(120000)/1000+phase)
    clean=_normalize(signal.resample_poly(_bp(sine,1,100,1000),1,2))
    out={"eeg_500":(w[0]*clean+w[1]*bg[0]+w[2]*bg[1])[2000:56000]}
    loc=json.loads(files("brain_emg").joinpath("data/tone_locations.json").read_text())
    for j,side in enumerate("AB"):
        mid,ok=loc[f"{index}_{side}_{family}"]
        if center=="nominal":
            mid=6
        elif not ok:
            raise ValueError("Center failed the independent location screen")
        out[side+"_midpoint"]=mid
        d=offset_mm//4
        half=spacing_mm//8
        grid=_contacts(index,side) if templates is None else np.asarray(templates[side],dtype=float)
        if (grid.ndim!=3 or grid.shape[:2]!=(72,13) or not np.isfinite(grid).all()
            or not 0<=_integer(template_zero,"template_zero")<grid.shape[2]):
            raise ValueError("Check 5 kHz template shape and zero index")
        command=np.sqrt(2)*np.sin(2*np.pi*frequency*(np.arange(655000)/5000-6-.006-.003*j)+phase)*(1-.1*j)
        if condition.endswith("_"+side):
            command.fill(0)
        key=seed+3000000*j+6000000*int(condition=="independent_"+side)
        sp=_spatial_raster(key,command,family,compensation)
        h=grid[:,[mid+d-half,mid+d+half],:].copy()
        left,right=emg(np.flatnonzero(sp).astype("int32"),h,template_zero)
        out[side+"_1k"]=right-left
        del sp
    return out


def tone_scores(observed,frequency,seconds=48):
    """Three-bin MSC for each representation and modality at native rates."""
    if seconds not in (9,18,48,108) or frequency not in (10,20,40):
        raise ValueError("Choose 9/18/48/108 s and 10/20/40 Hz")
    def spec(x,fs):
        v=x[:seconds*fs].reshape(seconds,fs)
        return np.fft.rfft((v-v.mean(1,keepdims=True))*np.hanning(fs+1)[:-1])[:,frequency-1:frequency+2]
    def msc(x,y):
        den=(abs(x)**2).sum(0)*(abs(y)**2).sum(0)
        if (den<=0).any():
            raise ValueError("No power in the selected bin")
        return float((abs((x*y.conj()).sum(0))**2/den).mean())
    eeg=spec(observed["eeg_500"],500)
    out={}
    for name,fn in [("interference",np.asarray),("rectified",np.abs)]:
        a,b=[spec(fn(observed[side+"_1k"]),1000) for side in "AB"]
        out[name]={"EEG_EMG":msc(eeg,a),"EMG_EMG":msc(a,b)}
    return out

