"""Synchronized scalp and muscle observations. Rates are part of each field name."""
from importlib.resources import files
import json
import math
import numpy as np
from scipy import signal
from .configurations import configuration
from .sources import generate_sources
from .simulation import preset, EPS, T0, synthesize_emg
from .observer import two_compartment, SCENARIOS
from ._frozen import kernels

BANDS = {"alpha": (5, 13), "beta": (13, 30), "gamma": (30, 50)}
PAIRS = ("EEG_EMG", "EMG_EMG")
REPRESENTATIONS = ("interference", "rectified")


def _integer(x, name, minimum=0):
    if isinstance(x, (bool, np.bool_)) or not isinstance(x, (int, np.integer)) or x < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(x)


def _bp(x, low, high, rate):
    sos = signal.butter(4, [low, high], fs=rate, btype="bandpass", output="sos")
    return signal.sosfiltfilt(sos, x)


def _normalize(x):
    # Seconds 4..24 in the paper. Short demos use the available complete seconds.
    a = (x[2000:12000] if len(x) >= 3000 else x).reshape(-1, 500).copy()
    a -= a.mean(1, keepdims=True)
    ft = np.fft.rfft(a * signal.windows.hann(500, sym=False), axis=1)
    scale = np.sqrt(np.mean(abs(ft)**2, axis=0)[1:101].sum())
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("No power in scalp calibration interval")
    return x / scale


def _background(seed, stream, size):
    freq = np.fft.rfftfreq(size, 1/500)
    shapes = [np.maximum(freq, 1.)**(-1), np.exp(-.5*((freq-10)/2)**2)]
    shapes[0][freq < 1] = 0
    shapes[1][0] = 0
    out = []
    for k, power in enumerate(shapes, 1):
        rng = np.random.default_rng(np.random.SeedSequence([20261205, seed, stream, k]))
        z = np.fft.rfft(rng.standard_normal(size))
        wave = np.fft.irfft(z * np.sqrt(power), n=size)
        out.append(_normalize(_bp(wave, 1, 100, 500)))
    return out


def change_band(x, fs, band, gain, event=None, *, prehistory_s=0):
    """Apply a fractional amplitude gain. Event is (onset_s, duration_s)."""
    if band not in BANDS or not np.isfinite(gain) or gain < 0:
        raise ValueError("Select alpha, beta or gamma and a finite nonnegative gain")
    x = np.asarray(x, dtype=float)
    lo, hi = BANDS[band]
    if x.ndim != 1 or not len(x) or not np.isfinite(x).all() or fs < 2*hi:
        raise ValueError("Invalid time series or sampling rate")
    freq = np.fft.rfftfreq(len(x), 1/fs)
    part = np.fft.irfft(np.fft.rfft(x)*((freq >= lo) & (freq < hi)), n=len(x))
    if event is None:
        return x + (gain-1)*part
    onset, duration = event
    start = round((onset+prehistory_s)*fs)
    size = round(duration*fs)
    if onset < 0 or duration < .1 or start < 0 or start+size > len(x):
        raise ValueError("Event must fit the recording and last >= 0.1 s")
    t = np.arange(size)
    ramp = np.minimum(1, np.minimum(t, size-t)/(fs//20))
    y = x.copy()
    y[start:start+size] += (gain-1)*(.5-.5*np.cos(np.pi*ramp))*part[start:start+size]
    return y


def _raster(q, config, seed, stream):
    """Stream units in blocks to bound transient RAM. Same OU draws and LIF kernel."""
    c = preset(config["profile"])
    tonic = config["tonic"]
    shared = .05 if tonic == T0 else EPS*tonic
    a = math.exp(-.0002/c["tau"])
    b = math.sqrt(max(0., 1-a*a))
    rng = np.random.default_rng(np.random.SeedSequence([seed, stream]))
    sp = np.empty((72, len(q)), np.uint8)
    for j in range(0, 72, 6):
        x = kernels.ou_raw(rng.standard_normal((6, len(q))), a, b)
        for row in x:
            row -= float(row[5000:].mean())
            row *= c["sigma"]/float(np.sqrt(np.mean(row[5000:]**2)))
            row[:] = 1.5e-9*(tonic+shared*q+row)
        sp[j:j+6] = kernels.lif(np.ascontiguousarray(x.T), np.arange(6),
            c["thresholds"][j:j+6], -.08, -.075, 1e7, .0002/.01, 90,
            float(np.exp(-.0002/.25)), .003)[0]
    return sp


def record(*, seed=65, duration_s=24, configuration_name="benchmark_c216",
           condition="both", band="beta", gain=1., event=None, muscles=2,
           motor_stream=51007, second_stream=52007, background_stream=64000,
           background_scale=1., target="joint", tone_hz=None, tone_amplitude=1.,
           second_gain=1., delays_ms=(0, 0), keep_spikes=True):
    """Simulate 1 or 2 ipsilateral pools, returning flat arrays and JSON metadata.

    Gain modifies the projected signals, never the frozen population equations.
    A tone replaces both projections with a controlled sinusoid. Private streams
    are independent. No force or MVC conversion. See docs/PROTOCOLS.md.
    """
    cfg = configuration(configuration_name)
    seed = _integer(seed, "seed")
    duration_s = _integer(duration_s, "duration_s", 2)
    streams = [_integer(k, "stream") for k in (motor_stream, second_stream, background_stream)]
    if _integer(muscles, "muscles", 1) > 2 or (muscles == 2 and streams[0] == streams[1]):
        raise ValueError("Choose one or two muscles with distinct private streams")
    if condition not in ("both", "off", "m1", "pmrf") or target not in ("joint","motor","scalp"):
        raise ValueError("Unknown source condition or gain target")
    if len(delays_ms) != 2 or not np.isfinite([*delays_ms, second_gain, background_scale, tone_amplitude]).all() or min(*delays_ms, second_gain, background_scale, tone_amplitude) < 0:
        raise ValueError("Delays, amplitudes and scales must be finite and nonnegative")
    if tone_hz is None and (any(delays_ms) or second_gain != 1 or tone_amplitude != 1):
        raise ValueError("Additional branch delays and amplitudes apply only to tones")
    if tone_hz is not None and (tone_hz not in (10,15,20,40) or condition != "both" or tone_amplitude == 0):
        raise ValueError("Use 10, 15, 20 or 40 Hz, positive amplitude and condition='both'")
    if event is not None:
        if len(event) != 2 or not np.isfinite(event).all() or not np.allclose(np.round(np.asarray(event)*500),np.asarray(event)*500,rtol=0,atol=1e-8):
            raise ValueError("Specify onset and duration on the 500 Hz grid")
        event = tuple(map(float, event))
    obs = json.loads(files("brain_emg").joinpath("data/scalp.json").read_text())
    w = np.sqrt(obs["power"])
    time = np.arange(duration_s*500)/500
    result = {"time_s": time}
    if tone_hz is None:
        src = generate_sources(seed, duration_s)
        dip = two_compartment(src["m1_e"], src["m1_i"], *SCENARIOS["balanced"])["q_A_m_per_effective_cell"]
        clean = _normalize(signal.resample_poly(_bp(obs["C3_CAR"]*dip,1,100,1000),1,2))
        commands = [src[condition+"_5k"]]*2
        for name in ("m1_ref","pmrf_ref","m1_e","m1_i","pmrf_e","pmrf_i"):
            result[name+"_1k"] = src[name]
    else:
        phase = 2*np.pi*tone_hz
        clean = _normalize(_bp(np.sin(phase*time),1,100,500))
        motor_time = np.arange(-5000,duration_s*5000)/5000
        commands = [tone_amplitude*g*np.sin(phase*(motor_time-d/1000))
                    for d,g in zip(delays_ms,(1,second_gain))]
    clean = change_band(clean,500,band,gain if target!="motor" else 1.,event)
    noise = _background(seed,streams[2],len(time))
    result["cortical_500"] = clean
    result["background_500"] = background_scale*(w[1]*noise[0]+w[2]*noise[1])
    result["eeg_500"] = w[0]*clean + result["background_500"]
    for i,name in enumerate("AB"[:muscles]):
        q = change_band(commands[i],5000,band,gain if target!="scalp" else 1.,event,prehistory_s=1)
        sp = _raster(q,cfg,seed,streams[i])
        emg = synthesize_emg(sp)
        result[name+"_command_5k"] = q[5000:]
        if keep_spikes:
            result[name+"_spikes_5k"] = sp[:,5000:]
            result[name+"_history_5k"] = sp[:,:5000]
        for rep in REPRESENTATIONS:
            result[f"{name}_{rep}_1k"] = emg[rep]
            result[f"{name}_{rep}_500"] = signal.resample_poly(emg[rep],1,2)
    result["metadata"] = dict(version="1.0.0", seed=seed, duration_s=duration_s, configuration=cfg,
        condition=condition, band=band, gain=float(gain), event=event, muscles=int(muscles),
        streams=streams, target=target, background_scale=float(background_scale),
        tone_hz=None if tone_hz is None else float(tone_hz), tone_amplitude=float(tone_amplitude),
        second_gain=float(second_gain), delays_ms=list(map(float,delays_ms)),
        keep_spikes=bool(keep_spikes), time_fs=500, calibration_s=[4 if duration_s>=6 else 0,min(24,duration_s)])
    return result


def pair(recording, modality, representation, *, donor=None):
    """Return aligned left and A signals at 500 Hz. Never rectify the EEG."""
    if modality not in PAIRS or representation not in REPRESENTATIONS:
        raise ValueError(f"Choose {PAIRS} and {REPRESENTATIONS}")
    left = recording if donor is None else donor
    key = "eeg_500" if modality=="EEG_EMG" else f"B_{representation}_500"
    if key not in left:
        raise ValueError("EMG_EMG requires a second muscle")
    x,y = left[key],recording[f"A_{representation}_500"]
    if x.shape != y.shape:
        raise ValueError("Pair needs equal recording lengths")
    return x,y


def raster(recording, muscle="A"):
    """Restore the prehistory expected by synthesize_emg and surface controls."""
    if muscle not in ("A","B") or muscle+"_history_5k" not in recording:
        raise ValueError("Requested muscle raster was not retained")
    return np.column_stack([recording[muscle+"_history_5k"],recording[muscle+"_spikes_5k"]])


def trial(root=65, index=0, *, duration=5, change_pct=10, keep_spikes=False):
    """Task-locked EEG with muscle A. Same child command across gain conditions."""
    child = int(np.random.SeedSequence([_integer(root,"root"),20261217,831474,
                                         _integer(index,"index")]).generate_state(1)[0])
    if duration not in (2,5) or change_pct not in (-10,-5,0,5,10):
        raise ValueError("Choose 2 or 5 s and -10, -5, 0, 5 or 10 percent")
    rec = record(seed=child, duration_s=24, gain=1+change_pct/100, event=(15,duration),
                 muscles=1, motor_stream=81001, background_stream=82001,keep_spikes=keep_spikes)
    rec["metadata"].update(root=int(root), index=int(index))
    return rec

