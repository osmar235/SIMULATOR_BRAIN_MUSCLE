"""Portable study recipes. No automatic simulations, inference or downloads."""
from importlib.resources import files
from pathlib import Path
import json
import csv
import numpy as np
from .recording import record,pair,trial,PAIRS,REPRESENTATIONS,_integer
from .measures import fourier,task_scores,TASK_METHODS

ROOTS=(65,*range(68,79),*range(2026120501,2026120519))
TABLES=("sources","archived_tests","direction","trials","processing_summary")


def article_rows(name,**filters):
    """Load archived synthetic summaries as strings, with exact column filters."""
    if name not in TABLES:
        raise ValueError(f"Choose from {TABLES}")
    path=files("brain_emg").joinpath(f"data/article_{name}.csv")
    with path.open("r",encoding="utf-8-sig") as f:
        table=csv.DictReader(f)
        if set(filters)-set(table.fieldnames):
            raise ValueError(f"Unknown column. Choose from {table.fieldnames}")
        return [r for r in table if all(r[k]==str(v) for k,v in filters.items())]


def save_recording(path, rec):
    """Write a self-contained NPZ without pickle, failing on existing paths."""
    path=Path(path)
    if path.suffix!=".npz":
        raise ValueError("Use a .npz file")
    arrays={k:v for k,v in rec.items() if k!="metadata"}
    arrays["metadata"]=json.dumps(rec["metadata"],allow_nan=False)
    with path.open("xb") as f:
        np.savez_compressed(f,**arrays)


def load_recording(path):
    with np.load(path,allow_pickle=False) as z:
        return {k:json.loads(z[k].item()) if k=="metadata" else z[k] for k in z.files}


def four_pairs(rec, *, band="beta", start=5, seconds=18, donor=None):
    """Fourier MSC for both pairs with and without full-wave rectification."""
    start_sample=round(start*500)
    stop=start_sample+round(seconds*500)
    if not 0<=start_sample<stop<=len(rec["time_s"]):
        raise ValueError("Analysis interval outside recording")
    return {arm:{rep:fourier(*(x[start_sample:stop] for x in pair(rec,arm,rep,donor=donor)),
                             band=band) for rep in REPRESENTATIONS} for arm in PAIRS}


def attenuation(seed=65, *, band="beta", gain=.95, seconds=108):
    """Fig. 6. Positive differences indicate decreases. No significance test."""
    if gain not in (.95,.975,1) or band not in ("alpha","beta"):
        raise ValueError("Study protocol supports alpha or beta, gain .95, .975 or 1")
    def get(g,a,b,e):
        rec=record(seed=seed,duration_s=120,gain=g,band=band,keep_spikes=False,
                   motor_stream=a,second_stream=b,background_stream=e)
        return four_pairs(rec,band=band,seconds=seconds)
    reduced=get(gain,51007,52007,64000)
    out={}
    for key,ref in [("fixed",get(1,51007,52007,64000)),("other",get(1,51008,52008,64001))]:
        out[key]={arm:{rep:ref[arm][rep]-reduced[arm][rep] for rep in REPRESENTATIONS}
                  for arm in PAIRS}
    return out


def noise_grid(seed=65, *, gain=.95, realizations=4):
    """Return [private input, EEG background] beta MSC for EEG with interference A.

    Keep the same seed and change gain to form matched differences. Each row or
    column can be held fixed. Cells share data and are not independent trials.
    """
    n=_integer(realizations,"realizations",1)
    if n>4:
        raise ValueError("Study used up to 4 realizations per source")
    z=[record(seed=seed,duration_s=120,muscles=1,keep_spikes=False,gain=gain,
              motor_stream=81001+i,background_stream=82001+i) for i in range(n)]
    return np.array([[fourier(a["A_interference_500"][2500:56500],b["eeg_500"][2500:56500])
                      for b in z] for a in z])


def task_series(root, n, *, duration=5, change_pct=10):
    """Run the first n child trials. Smaller n is one subset, not the 512-subset mean."""
    if _integer(n,"n",1)>40:
        raise ValueError("Use 1 to 40 trials")
    ans=task_scores(trial(root,j,duration=duration,change_pct=change_pct) for j in range(n))
    ans["root"]=int(root)
    ans["change_pct"]=change_pct
    ans["duration"]=duration
    ans["role"]="calibration" if root in ROOTS[:12] else ("evaluation" if root in ROOTS else "new")
    if n in (1,5,10,20,40) and root not in ROOTS[:12]:
        rows=article_rows("trials",duration=duration,trials=n,dose="0")
        cuts={row["method"]:float(row["cut"]) for row in rows}
        ans["threshold"]={}
        ans["decision"]={}
        for key,label in zip(TASK_METHODS,("Hann","Morlet_fixed","Morlet6","Local","Area")):
            v=ans["difference"][key]
            h=cuts[label]
            ans["threshold"][key]=h
            ans["decision"][key]=("increase" if v>0 else "decrease") if abs(v)>h else "inconclusive"
    return ans

