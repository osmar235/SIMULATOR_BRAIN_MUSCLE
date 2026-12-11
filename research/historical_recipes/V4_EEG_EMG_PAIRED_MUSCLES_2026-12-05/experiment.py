"""Frozen c216 extension: two private pools, historical EEG observer, saved N30 inputs."""
from pathlib import Path
import os,sys,json,hashlib,csv,time,math,importlib.util
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS']:os.environ[k]='1'
sys.dont_write_bytecode=True
P=Path(__file__).resolve().parent;ROOT=P.parent
os.environ['NUMBA_CACHE_DIR']=str(P/'numba_cache')
import numpy as np
from scipy import signal
from concurrent.futures import ProcessPoolExecutor,as_completed

def module(path,name):
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
E=module(ROOT/'V4_WAVELET_BOUNDARY_N30_2026-12-05/experiment.py','modal_N30_inputs')
H=module(ROOT/'V4_AR1_AREA_COMPARISON_2026-12-05/engine.py','modal_original_AR1_engine')
import numba
numba.config.CACHE_DIR=str(P/'numba_cache');os.environ['NUMBA_CACHE_DIR']=str(P/'numba_cache')
E.K=module(P/'kernels.py','modal_local_frozen_kernels')
Q=module(ROOT/'C7_2_GATE_E_RUN_KIT_2026-10-27/c7_2_e_two_compartment_observer.py','modal_two_compartment')
sha=E.sha;save=E.save;load=E.load;csvsave=E.csvsave
CAL=E.CAL;SEEDS=E.EVAL;DONORS=list(range(3000612000,3000612030));TIMES=E.TIMES;BANDS=E.BANDS
ARMS=['EEG_EMG','EMG_EMG','EEGclean_EMG'];METHODS=['Fourier','wavelet_mean','area_calibrated'];CONDS=['base','loss2p5','loss5','sham'];GAINS=[1,.975,.95,1]
EEG_SELECTION=ROOT/'V4_EEG_OBSERVER_CALIBRATION_2026-12-01/SELECTION.json'
CORTEX=ROOT/'C7_2_gate_e_source_observer/C7_2_E_hypothetical_effective_cell_seed65_balanced.npz'


def verify():
    r=load(P/'REGISTRATION.json')
    for k,v in r['design'].items():assert sha(P/k)==v,k
    return r

def register():
    assert load(P/'VALIDATION.json')['status']=='PASS';E.protected()
    inputs={}
    for f in [EEG_SELECTION,CORTEX,ROOT/'V4_WAVELET_BOUNDARY_N30_2026-12-05/REGISTRATION.json',ROOT/'V4_AR1_AREA_COMPARISON_2026-12-05/REGISTRATION.json',ROOT/'V4_RELEASE_PAPER_PREPARATION_2026-12-04/METHODS_RESULTS_v0_1.md',Path(E.__file__),Path(H.__file__),Path(Q.__file__)]:inputs[f.relative_to(ROOT).as_posix()]=sha(f)
    for d in ['trials','references']:
        for f in (E.OUT/d).glob('*.npz'):inputs[f.relative_to(ROOT).as_posix()]=sha(f)
    for f in (E.PKG/'src/brain_emg').rglob('*'):
        if f.is_file() and '__pycache__' not in f.parts:inputs[f.relative_to(ROOT).as_posix()]=sha(f)
    r={'date':'2026-12-05','design':{n:sha(P/n) for n in ['PROTOCOL.md','experiment.py','scoring.py','inference.py','exact_sign.py','kernels.py']},'inputs':inputs,'evaluation':SEEDS,'CAL':CAL,'donors':DONORS,'single_family_tests':1152,'prior_draft_unchanged':True,'preserved':E.protected(),'human_records_opened':False}
    if (P/'REGISTRATION.json').exists():assert load(P/'REGISTRATION.json')==r
    else:save(P/'REGISTRATION.json',r)
    print('MODAL_PROTOCOL_FROZEN',flush=True)

def bp(x,lo,hi,fs):return signal.sosfiltfilt(signal.butter(4,[lo,hi],fs=fs,btype='bandpass',output='sos'),x)

def norm(x):
    a=x[2000:12000].reshape(20,500).copy();a-=a.mean(1,keepdims=True)
    F=np.fft.rfft(a*signal.windows.hann(500,sym=False),axis=1)
    scale=float(np.sqrt(np.mean(abs(F)**2,axis=0)[1:101].sum()));assert scale>0
    return x/scale,scale

def background(seed,sham=False):
    parts=[]
    for k in [1,2]:
        rng=np.random.default_rng(np.random.SeedSequence([20261205,seed,64000+int(sham),k]))
        z=rng.standard_normal(60000);f=np.fft.rfftfreq(len(z),1/500)
        shape=np.maximum(f,1.)**(-1) if k==1 else np.exp(-.5*((f-10)/2)**2)
        shape[f<1 if k==1 else f==0]=0;wave=np.fft.irfft(np.fft.rfft(z)*np.sqrt(shape),n=len(z));wave,scale=norm(bp(wave,1,100,500));parts.append(wave)
    return parts

def orientation():
    with np.load(CORTEX) as d:q=d['source_dipole_A_m'];v=d['scalp_V_per_effective_cell'];names=d['channel_names'].tolist();c=v[names.index('C3')]-v.mean(axis=0)
    coefficient=float(q@c/(q@q));assert np.max(abs(c-coefficient*q))<1e-20
    return coefficient

def source_bundle(seed):
    S=E.generate_sources(seed,120);q=S['both_5k']
    if seed in E.OLD:
        old=E.command(seed);assert np.max(abs(old-q))<1e-11;q=old
    dip=Q.two_compartment(S['m1_e'],S['m1_i'],*Q.SCENARIOS['balanced'])['q_A_m_per_effective_cell']
    clean,normalizer=norm(signal.resample_poly(bp(orientation()*dip,1,100,1000),1,2))
    w=load(EEG_SELECTION)['selected']['weights'];bg=background(seed);shbg=background(seed,True)
    eeg=np.sqrt(w[0])*clean+np.sqrt(w[1])*bg[0]+np.sqrt(w[2])*bg[1]
    eegsh=np.sqrt(w[0])*clean+np.sqrt(w[1])*shbg[0]+np.sqrt(w[2])*shbg[1]
    return q,{'clean':clean,'EEG':eeg,'EEG_sham':eegsh,'background':np.array(bg),'background_sham':np.array(shbg),'M1_ref':S['m1_ref'],'PMRF_ref':S['pmrf_ref'],'cortical_normalizer':np.array(normalizer)}

def attenuate(x,fs,band,loss):
    lo,hi=next((l,h) for b,l,h in BANDS if b==band);F=np.fft.rfft(x);f=np.fft.rfftfreq(len(x),1/fs);mask=(f>=lo)&(f<hi)
    part=np.fft.irfft(F*mask,n=len(x));y=x-loss*part;Y=np.fft.rfft(y)
    assert abs((abs(Y[mask])**2).sum()/(abs(F[mask])**2).sum()-(1-loss)**2)<1e-10
    assert np.max(abs(Y[~mask]-F[~mask]))/np.max(abs(F))<1e-11
    return y

def write_pool(seed,key,q,noise,base,nh,stream):
    file=P/'poolB'/f'{seed}_{key}.npz';meta=file.with_suffix('.json')
    if file.exists():assert sha(file)==load(meta)['sha256'];return load(meta)
    start=time.perf_counter();sp,V,Vth,since=E.neural(q,noise,base);emg=E.synthesize_emg(sp);rates=sp[:,25000:575000].sum(1)/110
    cv=[]
    for row in sp[:,25000:575000]:
        intervals=np.diff(np.flatnonzero(row));assert len(intervals)==0 or intervals.min()>=90
        if len(intervals)>=5:cv.append(float(intervals.std(ddof=1)/intervals.mean()))
    np.savez_compressed(file,physical_1k=emg['emg_physical'],interference=signal.resample_poly(emg['interference'],1,2),rectified=signal.resample_poly(emg['rectified'],1,2),rates=rates,final_V=V,final_Vth=Vth,since=since)
    row={'seed':seed,'key':key,'sha256':sha(file),'private_stream':stream,'private_noise_sha256':nh,'command_sha256':hashlib.sha256(q.tobytes()).hexdigest(),'spikes_sha256':hashlib.sha256(sp.tobytes()).hexdigest(),'mean_rate_hz':float(rates.mean()),'active_ge1Hz':int((rates>=1).sum()),'median_ISI_CV':float(np.median(cv)),'elapsed_s':time.perf_counter()-start}
    save(meta,row);print('POOL_B_COMPLETE',seed,key,round(row['elapsed_s'],1),flush=True);return row

def generate(seed):
    verify();file=P/'sources'/f'{seed}.npz';meta=file.with_suffix('.json')
    if file.exists():assert sha(file)==load(meta)['sha256'];q=E.command(seed) if seed not in DONORS else E.generate_sources(seed,120)['both_5k']
    else:
        q,bundle=source_bundle(seed);np.savez_compressed(file,**bundle)
        save(meta,{'seed':seed,'sha256':sha(file),'command_sha256':hashlib.sha256(q.tobytes()).hexdigest(),'role':'donor' if seed in DONORS else ('CAL' if seed in CAL else 'evaluation')})
    results=[];x,base=E.noise(seed,53007 if seed in DONORS else 52007);nh=hashlib.sha256(x.tobytes()).hexdigest();stream=53007 if seed in DONORS else 52007
    results.append(write_pool(seed,'base',q,x,base,nh,stream))
    if seed not in DONORS:
        for b,_,_ in BANDS:
            for loss in [.025,1-.95]:results.append(write_pool(seed,b+('_g0975' if loss==.025 else '_g0950'),attenuate(q,5000,b,loss),x,base,nh,stream))
        del x
        if seed in SEEDS:
            x,base=E.noise(seed,52008);nh=hashlib.sha256(x.tobytes()).hexdigest();results.append(write_pool(seed,'sham',q,x,base,nh,52008))
    return results

def forward(workers=2):
    for folder in ['sources','poolB','scores','sensitivity','calibration']:(P/folder).mkdir(exist_ok=True)
    records=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for f in as_completed([pool.submit(generate,s) for s in CAL+SEEDS+DONORS]):records.extend(f.result())
    assert len(records)==225;save(P/'POOL_INDEX.json',records);print('ALL225_NEW_POOL_CONDITIONS_COMPLETE',flush=True)

def y(seed,b,c,r,which='A',fs=500):
    if which=='A':f=E.OUT/'trials'/f'{seed}_sham.npz' if c==3 else E.path(seed,b,GAINS[c])
    else:
        key='sham' if c==3 else ('base' if c==0 else b+('_g0975' if c==1 else '_g0950'));f=P/'poolB'/f'{seed}_{key}.npz'
    with np.load(f) as d:
        if fs==500:return d['rectified' if r else 'interference'].copy()
        physical=d['physical_1k'].copy()
    z=bp(physical,5,180,1000);return abs(z) if r else z

def left(seed,b,c,r,arm,fs=500):
    if arm=='EMG_EMG':return y(seed,b,c,r,'B',fs)
    with np.load(P/'sources'/f'{seed}.npz') as d:
        clean=d['clean'].copy();w=load(EEG_SELECTION)['selected']['weights'];base=d['EEG'].copy() if c!=3 else d['EEG_sham'].copy()
    if c in [1,2]:
        g=attenuate(clean,500,b,1-GAINS[c]);base+=np.sqrt(w[0])*(g-clean);clean=g
    z=clean if arm=='EEGclean_EMG' else base
    return z if fs==500 else signal.resample_poly(z,2,1)

if __name__=='__main__':register();forward()