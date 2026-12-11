"""Portable NumPy-only reconstruction from saved score and MC arrays."""
from pathlib import Path
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import sys,csv,json,hashlib,numpy as np
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P));from exact_sign import pvalues,holm
M=['Fourier','wavelet_mean','area_calibrated'];C=['base','loss2p5','loss5','sham']
def name(t):return str(int(t)) if float(t).is_integer() else str(t)
def main():
    manifest=json.loads((P/'MANIFEST.json').read_text())
    for n,h in manifest.items():
        with (P/n).open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==h,n
    rows=list(csv.DictReader((P/'ALL_1152_TESTS.csv').open(encoding='utf-8')));cache={};sens={};V=[]
    for row in rows:
        arm,b,t=row['arm'],row['band'],float(row['effective_s']);ri=['interference','rectified'].index(row['readout']);key=(arm,b,t)
        if key not in cache:
            with np.load(P/'scores'/f'{arm}_{b}_{name(t+2)}.npz') as d:cache[key]={k:d[k].copy() for k in ['matched','null','calibration_sd']}
        data=cache[key];a=data['matched'];n=data['null'];sd=data['calibration_sd'][0]
        if (arm,b) not in sens and arm!='EEGclean_EMG':
            with np.load(P/'sensitivity'/f'{arm}_{b}_11.npz') as d:
                assert np.allclose(d['AR1_thresholds'],np.percentile(d['MC_temporal_medians'],95,axis=3),rtol=0,atol=1e-12)
                sens[arm,b]={k:d[k].copy() for k in ['areas','calibration_sd']}
        if row['kind']=='direct_method':
            delta=[];scale=[];c=C.index(row['condition'])
            for method in row['method_or_comparison'].split('_minus_'):
                if method in M:k=M.index(method);delta.append(a[0,ri,k]-a[c,ri,k]);scale.append(sd[ri,k])
                else:k=['Ucal1000','Uar1_30'].index(method);q=sens[arm,b];delta.append(q['areas'][0,ri,k]-q['areas'][1,ri,k]);scale.append(q['calibration_sd'][ri,k])
            valid=scale[0]>0 and scale[1]>0 and np.isfinite(sum(scale));v=delta[0]/scale[0]-delta[1]/scale[1] if valid else np.zeros(30)
        elif row['method_or_comparison'] in M:
            k=M.index(row['method_or_comparison']);v=a[0,ri,k]-n[ri,k] if row['kind']=='association' else a[0,ri,k]-a[C.index(row['condition']),ri,k]
        else:
            k=['Ucal1000','Uar1_30'].index(row['method_or_comparison']);z=sens[arm,b]['areas'];c={'association':3,'attenuation':1,'zero_sham':2}[row['kind']];v=z[0,ri,k]-z[c,ri,k]
        V.append(v)
    V=np.array(V)
    with np.load(P/'INFERENCE_VECTORS.npz') as d:assert np.array_equal(V,d['vectors']);two=d['two_sided']
    p=np.concatenate([pvalues(V[i:i+64],two[i:i+64]) for i in range(0,len(V),64)]);q=holm(p)
    assert np.array_equal(p,np.array([float(r['p_exact']) for r in rows]));assert np.array_equal(q,np.array([float(r['p_Holm1152']) for r in rows]))
    print(json.dumps({'status':'PASS','artifact_hashes':len(manifest),'reconstructed_tests':len(rows),'MC_thresholds_recomputed':True,'exact_p_and_Holm_reproduced':True,'neural_resimulation':False}))
if __name__=='__main__':main()