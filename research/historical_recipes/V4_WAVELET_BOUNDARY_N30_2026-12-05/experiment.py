'''Boundary follow-up with 2.5pct attenuation, nine useful seconds and real zero-change repeat.'''
from pathlib import Path
import os,sys,json,hashlib,time,csv,math,importlib.util,shutil
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS']:os.environ[k]='1'
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[1];OUT=Path(__file__).resolve().parent
os.environ['NUMBA_CACHE_DIR']=str(OUT/'numba_cache')
PREVIOUS=ROOT/'V4_WAVELET_DETECTION_BOUNDARY_2026-12-05'
PKG=ROOT/'V4_SHAREABLE_RESEARCH_v0_2_2026-12-04'
sys.path.insert(0,str(PKG/'src'))
import numpy as np
from scipy import signal
from concurrent.futures import ProcessPoolExecutor,as_completed
from brain_emg.simulation import preset,synthesize_emg,EPS
from brain_emg.sources import generate_sources
from brain_emg._frozen import kernels as K
from brain_emg.wavelet import prepare_wavelet,coherence_from_cached
from brain_emg.comparison import fourier_band_coherence
def module(path,name):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m
A=module(ROOT/'V4_FOURIER_WAVELET_COMMON_NULL_2026-12-05/analysis.py','area_previous_common')
A.FS=500
AREA=module(ROOT/'V4_FOURIER_WAVELET_COMMON_NULL_2026-12-05/area_rate_candidate.py','area_author_function')
FS=500;CAL=[801,802,803];OLD=list(A.SEEDS);NEW=list(range(2026120501,2026120519));EVAL=OLD+NEW;N=30
BANDS=[('alpha',5,13),('beta',13,30)]
GAINS=[1.,.975,.95];TIMES=[6.5,11,20,50,110]
LEVEL=4.099447202166065
sha=A.sha;save=A.save;load=A.load;csvsave=A.csvsave

def protected():return A.preserved()
def verify():
    r=load(OUT/'REGISTRATION.json')
    for p,h in r['design'].items():assert sha(OUT/p)==h,('design changed',p)
    for p,h in r['upstream'].items():assert sha(ROOT/p)==h,('upstream changed',p)
    return r
def register():
    assert load(OUT/'VALIDATION.json')['status']=='PASS'
    upstream={}
    for p in (PKG/'src/brain_emg').rglob('*.py'):upstream[str(p.relative_to(ROOT)).replace('\\','/')]=sha(p)
    for p in [ROOT/'V4_FOURIER_WAVELET_COMMON_NULL_2026-12-05/analysis.py',ROOT/'V4_FOURIER_WAVELET_COMMON_NULL_2026-12-05/area_rate_candidate.py',
              ROOT/'V4_THREE_MODEL_BENCHMARK_2026-12-04/OPERATING_POINT.json']:
        upstream[str(p.relative_to(ROOT)).replace('\\','/')]=sha(p)
    for p in [PREVIOUS/'experiment.py',PREVIOUS/'REGISTRATION.json',PREVIOUS/'INFERENCE_MATRICES.npz']+list((PREVIOUS/'scores').glob('*')):
        upstream[p.relative_to(ROOT).as_posix()]=sha(p)
    d={'date':'2026-12-05','calibration':CAL,'evaluation':EVAL,'profile':'c216','external_level':LEVEL,
       'gains':GAINS,'bands':BANDS,'windows_nominal_s':TIMES,'analysis_fs':FS,
       'design':{n:sha(OUT/n) for n in ['PROTOCOL.md','experiment.py','inference.py','exact_sign.py','PRIOR_STAGE_MANIFEST.json']},
       'upstream':upstream,'preserved':protected(),'human_data_used':False,'new_neural_parameter_fits':0}
    p=OUT/'REGISTRATION.json'
    if p.exists():assert load(p)==json.loads(json.dumps(d))
    else:save(p,d)
    print('ATTENUATION_DESIGN_FROZEN',flush=True)

def path(seed,b,g):
    key='base' if g==1 else f'{b}_g{int(round(g*1000)):04}'
    return OUT/'trials'/f'{seed}_{key}.npz'
def command(seed):
    p=ROOT/'V4_THREE_MODEL_BENCHMARK_2026-12-04/inputs'/f'COMMAND_{seed}.npz'
    if seed in OLD:
        with np.load(p) as d:return d['both'].copy()
    return generate_sources(seed,120)['both_5k']
def project(q,lo,hi):
    F=np.fft.rfft(q);freq=np.fft.rfftfreq(len(q),1/5000)
    mask=(freq>=lo)&(freq<hi)
    part=np.fft.irfft(F*mask,n=len(q))
    assert abs(part.mean())<1e-13
    return part,mask,F
def noise(seed,stream=51007):
    c=preset('c216_research');L=605000
    rng=np.random.default_rng(np.random.SeedSequence([seed,stream]))
    e=rng.standard_normal((72,L));a=math.exp(-.0002/c['tau']);b=math.sqrt(max(0,1-a*a))
    x=K.ou_raw(e,a,b);del e
    for j in range(72):
        x[j]-=float(x[j,5000:].mean());x[j]*=c['sigma']/float(np.sqrt(np.mean(x[j,5000:]**2)))
    return x,c['thresholds']
def neural(q,x,base):
    im=np.empty_like(x)
    for j in range(72):im[j]=1.5e-9*(LEVEL+EPS*LEVEL*q+x[j])
    return K.lif(np.ascontiguousarray(im.T),np.arange(72),base,-.08,-.075,1e7,.0002/.01,90,float(np.exp(-.0002/.25)),.003)
def store_run(seed,band,g,q,qg,x,base,noise_hash,sham=False):
    p=OUT/'trials'/f'{seed}_sham.npz' if sham else path(seed,band,g)
    if p.exists():
        r=load(p.with_suffix('.json'));assert sha(p)==r['sha256'];return r
    t=time.perf_counter();_,mask,F=project(q,*next((l,h) for b,l,h in BANDS if b==band))
    delivered=np.fft.rfft(qg)
    ratio=float(np.sum(abs(delivered[mask])**2)/np.sum(abs(F[mask])**2))
    outside=float(np.max(abs(delivered[~mask]-F[~mask]))/np.max(abs(F)))
    assert abs(ratio-g*g)<1e-11 and outside<1e-11
    sp,V,Vth,since=neural(qg,x,base);emg=synthesize_emg(sp)
    rates=sp[:,25000:575000].sum(1)/110;cvs=[]
    for row in sp[:,25000:575000]:
        dt=np.diff(np.flatnonzero(row));assert not len(dt) or dt.min()>=90
        if len(dt)>=5:cvs.append(float(dt.std(ddof=1)/dt.mean()))
    np.savez_compressed(p,physical_1k=emg['emg_physical'],interference=signal.resample_poly(emg['interference'],1,2),
        rectified=signal.resample_poly(emg['rectified'],1,2),rates=rates,final_V=V,final_Vth=Vth,since=since)
    r={'seed':seed,'band':'all_sham' if sham else band,'gain':g,'condition':'sham' if sham else 'attenuation',
       'file':p.relative_to(OUT).as_posix(),'sha256':sha(p),'spikes_sha256':hashlib.sha256(sp.tobytes()).hexdigest(),
       'private_noise_sha256':noise_hash,'private_stream':51008 if sham else 51007,
       'command_sha256':hashlib.sha256(qg.tobytes()).hexdigest(),'band_power_ratio':ratio,'outside_band_relative_error':outside,
       'mean_rate_hz':float(rates.mean()),'active_ge1Hz':int((rates>=1).sum()),'median_ISI_CV':float(np.median(cvs)),
       'interference_rms':float(np.sqrt(np.mean(emg['interference']**2))),'elapsed_s':time.perf_counter()-t,'reused':False}
    save(p.with_suffix('.json'),r);print('BOUNDARY_SIMULATED',seed,band,g,'sham' if sham else 'paired_noise',flush=True)
    return r

def seed_run(seed):
    verify();(OUT/'trials').mkdir(exist_ok=True);(OUT/'references').mkdir(exist_ok=True);records=[]
    if seed in OLD+CAL:
        previous=[r for r in load(PREVIOUS/'TRIAL_INDEX.json') if r['seed']==seed]
        assert len(previous)==(6 if seed in OLD else 5)
        for row in previous:
            r=dict(row);src=PREVIOUS/r['file'];assert sha(src)==r['sha256'];dest=OUT/r['file']
            if not dest.exists():shutil.copyfile(src,dest)
            assert sha(dest)==r['sha256'];r['reused']=True;save(dest.with_suffix('.json'),r);records.append(r)
        shutil.copyfile(PREVIOUS/'references'/f'{seed}.npz',OUT/'references'/f'{seed}.npz')
        print('N30_REUSED_SEED',seed,flush=True);return records
    q=command(seed);assert q.shape==(605000,);refs={};parts={}
    for b,lo,hi in BANDS:
        part,_,_=project(q,lo,hi);parts[b]=part;refs[b]=part[5000::10];refs[b+'_1k']=part[5000::5]
    np.savez_compressed(OUT/'references'/f'{seed}.npz',**refs)
    x,base=noise(seed);h=hashlib.sha256(x.tobytes()).hexdigest()
    r=store_run(seed,'alpha',1.,q,q,x,base,h);r['condition']='base';save((OUT/r['file']).with_suffix('.json'),r);records.append(r)
    for b,_,_ in BANDS:
        for g in [.975,.95]:
            loss=.025 if g==.975 else 1-g
            records.append(store_run(seed,b,g,q,q-loss*parts[b],x,base,h))
    del x
    x,base=noise(seed,51008);sh=hashlib.sha256(x.tobytes()).hexdigest();assert sh!=h
    records.append(store_run(seed,'alpha',1.,q,q,x,base,sh,True));del x
    return records

def simulate(workers=2):
    verify();records=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for f in as_completed([pool.submit(seed_run,s) for s in CAL+EVAL]):records+=f.result()
    assert len(records)==195 and sum(not r['reused'] for r in records)==108
    csvsave(OUT/'TRIAL_FEATURES.csv',records);save(OUT/'TRIAL_INDEX.json',records);protected()
    print('ALL195_N30_CONDITIONS_COMPLETE',flush=True)

def cw(x):return prepare_wavelet(x-x.mean(),fs=FS,fmin=4,fmax=140)
def ordinary(grid,x,y,threshold=None,full=False):
    cross=grid.smooth(x['w'],y['w'])
    R=np.clip(abs(cross[:,FS:-FS])**2/(x['auto'][:,FS:-FS]*y['auto'][:,FS:-FS]),0,1)
    assert np.isfinite(R).all()
    X=x['fft'];Y=y['fft']
    F=float((abs(np.sum(X.conj()*Y,axis=0))**2/(np.sum(abs(X)**2,axis=0)*np.sum(abs(Y)**2,axis=0))).mean())
    W=float(grid.weights@R.mean(1))
    area=np.nan
    if threshold is not None:
        band=[(grid.bins[0],grid.bins[-1]+1,'coh_med_band','unused')]
        area=AREA.compute_band_covpow(R,None,grid.freqs,np.ones_like(R,bool),R>threshold[:,None],band,1/FS)['coh_arearate_band']
    return (np.array([F,W,area]),R) if full else np.array([F,W,area])

class AnalysisGrid(A.Grid):
    def feature(self,cwt,x):
        z=x[FS:-FS]
        if len(z)%FS==0:return super().feature(cwt,x)
        assert len(z)==int(4.5*FS)
        starts=list(range(0,len(z)-FS+1,FS));starts.append(len(z)-FS)
        v=np.stack([z[a:a+FS] for a in starts]);v-=v.mean(1,keepdims=True)
        w=np.ascontiguousarray(cwt['W'][self.lo:self.hi])
        ft=np.fft.rfft(v*signal.windows.hann(FS,sym=False),axis=1)[:,self.bins]
        return {'w':w,'auto':self.smooth(w,w,True),'fft':ft}

def measure_job(task):
    band,T=task;verify();lo,hi=next((l,h) for b,l,h in BANDS if b==band)
    dest=OUT/'scores'/f'{band}_{T}.npz';meta=dest.with_suffix('.json')
    if dest.exists():assert sha(dest)==load(meta)['sha256'];return load(meta)
    t=time.perf_counter();a=4*FS;b=a+int(round(T*FS));refs={};grid=None;newwindow=T==6.5
    old=None;thresholds=[];sd=[]
    if not newwindow:
        previous=PREVIOUS/'scores'/f'{band}_{T}.npz';assert sha(previous)==load(previous.with_suffix('.json'))['sha256']
        with np.load(previous) as d:old=d['matrices'].copy();thresholds=d['thresholds'].copy();sd=d['calibration_sd'].copy();freq=d['freqs'].copy()
    for seed in (CAL+EVAL if newwindow else EVAL):
        with np.load(OUT/'references'/f'{seed}.npz') as d:x=d[band][a:b]
        C=cw(x)
        if grid is None:
            grid=AnalysisGrid(C,(lo,hi-1))
            if not newwindow:assert np.array_equal(grid.freqs,freq)
        refs[seed]=grid.feature(C,x)
    matrices=np.empty((4,2,3,N,N))
    if old is not None:matrices[:,:,:,:12,:12]=old
    for ci,(cond,g) in enumerate([('base',1.),('loss2p5',.975),('loss5',.95),('sham',1.)]):
        tr=[];sc=[]
        for ri,rname in enumerate(['interference','rectified']):
            if newwindow:
                if cond=='sham':threshold=thresholds[0][ri];sigma=sd[0][ri]
                else:
                    maps=[];vals=[]
                    for target in CAL:
                        with np.load(path(target,band,g)) as d:y=d[rname][a:b]
                        Y=grid.feature(cw(y),y)
                        for source in CAL:
                            if source!=target:
                                v,R=ordinary(grid,refs[source],Y,full=True);maps.append(R);vals.append(v)
                    threshold=np.quantile(np.concatenate(maps,axis=1),.95,axis=1)
                    sigma=np.array([ordinary_area(v,R,grid,threshold) for v,R in zip(vals,maps)]).std(0,ddof=1)
                    assert np.isfinite(sigma).all() and (sigma>0).all()
                tr.append(threshold);sc.append(sigma)
            else:threshold=thresholds[ci,ri]
            for j,target in enumerate(EVAL):
                f=OUT/'trials'/f'{target}_sham.npz' if cond=='sham' else path(target,band,g)
                with np.load(f) as d:y=d[rname][a:b]
                Y=grid.feature(cw(y),y)
                for i,source in enumerate(EVAL):
                    if old is not None and i<12 and j<12:continue
                    matrices[ci,ri,:,i,j]=ordinary(grid,refs[source],Y,threshold)
                if j%10==9:print('N30_SCORE_PROGRESS',band,T,cond,rname,j+1,round(time.perf_counter()-t,1),flush=True)
        if newwindow:thresholds.append(tr);sd.append(sc)
    if old is not None:assert np.array_equal(matrices[:,:,:,:12,:12],old)
    np.savez_compressed(dest,matrices=matrices,thresholds=np.asarray(thresholds),calibration_sd=np.asarray(sd),freqs=grid.freqs)
    result={'band':band,'buffered_s':T,'effective_s':T-2,'n_eval':N,'sha256':sha(dest),
        'previous_score_sha256':sha(previous) if not newwindow else None,'thresholds_reused_bitwise':not newwindow,
        'new45s_calibration_CAL_only':newwindow,'old12_block_reused_bitwise':old is not None,'elapsed_s':time.perf_counter()-t}
    save(meta,result);return result

def ordinary_area(values,R,grid,threshold):
    band=[(grid.bins[0],grid.bins[-1]+1,'coh_med_band','unused')]
    v=values.copy()
    v[2]=AREA.compute_band_covpow(R,None,grid.freqs,np.ones_like(R,bool),R>threshold[:,None],band,1/FS)['coh_arearate_band']
    return v
def measure(workers=2):
    verify();(OUT/'scores').mkdir(exist_ok=True)
    records=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for f in as_completed([pool.submit(measure_job,(b,T)) for b,_,_ in BANDS for T in TIMES]):records.append(f.result())
    save(OUT/'SCORE_INDEX.json',records);print('ALL10_N30_SCORE_JOBS_COMPLETE',flush=True)
def validate():
    rng=np.random.default_rng(20261205)
    q=rng.normal(size=155000);p,mask,F=project(q,13,30)
    for g in GAINS:
        y=q-(1-g)*p;fy=np.fft.rfft(y)
        assert np.max(abs(fy[mask]-g*F[mask]))/np.max(abs(F))<1e-12
        assert np.max(abs(fy[~mask]-F[~mask]))/np.max(abs(F))<1e-12
    checks=[]
    for band,lo,hi in BANDS:
        x,y=rng.normal(size=(2,20*FS));y+=.4*x
        CX,CY=cw(x),cw(y);grid=AnalysisGrid(CX,(lo,hi-1));X,Y=grid.feature(CX,x),grid.feature(CY,y)
        score=ordinary(grid,X,Y,np.full(len(grid.ids),.5))
        from brain_emg.wavelet import band_summary
        result=coherence_from_cached(CX,CY)
        expected=band_summary(result,band_hz=(lo,hi-1),start_s=1,stop_s=19)
        ef=fourier_band_coherence(x,y,fs=FS,band_hz=(lo,hi-1),start_s=1,stop_s=19)
        assert abs(score[0]-ef)<1e-12 and abs(score[1]-expected)<1e-11
        checks.append({'band':band,'F_error':abs(score[0]-ef),'W_error':abs(score[1]-expected)})
    from brain_emg.wavelet import band_summary
    q=command(65)
    record=next(r for r in load(ROOT/'V4_THREE_MODEL_BENCHMARK_2026-12-04/TRIAL_INDEX.json') if r['seed']==65 and r['model']=='c216' and r['condition']=='both')
    with np.load(ROOT/record['file']) as d:
        y1=signal.sosfiltfilt(signal.butter(4,[5,180],fs=1000,btype='bandpass',output='sos'),d['emg_physical'])
    y5=signal.resample_poly(y1,1,2)[2000:12000];y1=y1[4000:24000]
    for band,lo,hi in BANDS:
        part,_,_=project(q,lo,hi)
        x1=part[5000::5][4000:24000];x5=part[5000::10][2000:12000]
        w1=band_summary(coherence_from_cached(prepare_wavelet(x1,fs=1000,fmax=140),prepare_wavelet(y1-y1.mean(),fs=1000,fmax=140)),band_hz=(lo,hi-1),start_s=1,stop_s=19)
        w5=band_summary(coherence_from_cached(cw(x5),cw(y5)),band_hz=(lo,hi-1),start_s=1,stop_s=19)
        f1=fourier_band_coherence(x1,y1,fs=1000,band_hz=(lo,hi-1),start_s=1,stop_s=19)
        f5=fourier_band_coherence(x5,y5,fs=500,band_hz=(lo,hi-1),start_s=1,stop_s=19)
        assert abs(w1-w5)<.02 and abs(f1-f5)<.01
        checks.append({'band':band,'actual_1k_vs500':True,'F_error':abs(f1-f5),'W_error':abs(w1-w5)})
    save(OUT/'VALIDATION.json',{'status':'PASS','checks':checks,'projection_g1_exact':True,'projection_band_and_rest_verified':True})
    print('ATTENUATION_NUMERIC_TESTS_PASSED',flush=True)
validate_previous=validate
def validate():
    validate_previous();d=load(OUT/'VALIDATION.json');rng=np.random.default_rng(202612051)
    for band,lo,hi in BANDS:
        x,y=rng.normal(size=(2,11*FS));y+=.2*x;CX,CY=cw(x),cw(y);grid=AnalysisGrid(CX,(lo,hi-1))
        value=ordinary(grid,grid.feature(CX,x),grid.feature(CY,y),np.full(len(grid.freqs),.5))
        from brain_emg.wavelet import band_summary
        W=band_summary(coherence_from_cached(CX,CY),band_hz=(lo,hi-1),start_s=1,stop_s=10)
        F=fourier_band_coherence(x,y,fs=FS,band_hz=(lo,hi-1),start_s=1,stop_s=10)
        assert abs(value[0]-F)<1e-12 and abs(value[1]-W)<1e-11
        d['checks'].append({'band':band,'nine_valid_seconds':True,'F_error':abs(value[0]-F),'W_error':abs(value[1]-W)})
    for band,lo,hi in BANDS:
        x,y=rng.normal(size=(2,int(6.5*FS)));y+=.2*x;CX,CY=cw(x),cw(y);grid=AnalysisGrid(CX,(lo,hi-1))
        score=ordinary(grid,grid.feature(CX,x),grid.feature(CY,y),np.full(len(grid.freqs),.5))
        def direct(q):
            z=q[FS:-FS];parts=[z[i:i+FS] for i in [0,FS,2*FS,3*FS,int(3.5*FS)]]
            F=np.stack([np.fft.rfft((v-v.mean())*signal.windows.hann(FS,sym=False)) for v in parts])
            return F[:,grid.bins]
        xx,yy=direct(x),direct(y);expected=(abs(np.sum(xx.conj()*yy,axis=0))**2/(np.sum(abs(xx)**2,axis=0)*np.sum(abs(yy)**2,axis=0))).mean()
        assert abs(score[0]-expected)<1e-12 and len(x[FS:-FS])==2250
        from brain_emg.wavelet import band_summary
        w=band_summary(coherence_from_cached(CX,CY),band_hz=(lo,hi-1),start_s=1,stop_s=5.5)
        assert abs(score[1]-w)<1e-11
        d['checks'].append({'band':band,'four_point_five_valid_seconds':True,'F_explicit5epochs_error':float(abs(score[0]-expected)),'W_fullAPI_error':float(abs(score[1]-w))})
    save(OUT/'VALIDATION.json',d);print('NINE_AND_FOUR_POINT_FIVE_SECONDS_API_PARITY_PASS',flush=True)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('action',choices=['validate','register','simulate','measure']);p.add_argument('--workers',type=int,default=2);a=p.parse_args()
    if a.action=='validate':validate()
    elif a.action=='register':register()
    elif a.action=='simulate':simulate(a.workers)
    elif a.action=='measure':measure(a.workers)
