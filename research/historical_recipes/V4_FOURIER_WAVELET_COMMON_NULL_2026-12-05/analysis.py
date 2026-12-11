'''Common random-label inference on frozen saved simulations. No model fitting.'''
from pathlib import Path
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS']:
    os.environ[key]='1'
import sys,json,hashlib,time,csv,argparse
sys.dont_write_bytecode=True
import numpy as np
from scipy import signal,fft,stats
from concurrent.futures import ProcessPoolExecutor,as_completed
ROOT=Path(__file__).resolve().parents[1];OUT=Path(__file__).resolve().parent
PKG=ROOT/'V4_SHAREABLE_RESEARCH_v0_2_2026-12-04'
sys.path.insert(0,str(PKG/'src'))
from brain_emg.wavelet import prepare_wavelet,partial_from_cached,band_summary
from brain_emg.comparison import fourier_band_coherence
SEEDS=[65,68,69,70,71,72,73,74,75,76,77,78]
MODELS=['V4','c216','MyoGen72'];CONDS=['off','m1','pmrf','both']
READOUTS=['interference','rectified'];SOURCES=['M1','PMRF']
DURATIONS=[20,50,110];BANDS={'M1':(15,30),'PMRF':(5,10)}
FS=250;TRAIN=8192;CHECK=8192

def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def load(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def save(p,d):Path(p).write_text(json.dumps(d,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def csvsave(p,rows):
    with Path(p).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def preserved():
    m=load(ROOT/'V4_ARTIGO_CANDIDATO/inventario/manifesto_sha256.json')
    for r in m['files']:assert sha(ROOT/'V4_ARTIGO_CANDIDATO/codigo'/r['file'])==r['sha256']
    p=load(ROOT/'V4_RELEASE_PAPER_PREPARATION_2026-12-04/DELIVERY_PROVENANCE.json')
    h={k:v for k,v in p['preserved'].items() if isinstance(v,str)}
    for k,v in h.items():assert sha(ROOT/k)==v,k
    for folder,name in [('V4_RELEASE_PAPER_PREPARATION_2026-12-04','package_archive'),('V4_WAVELET_COMPARISON_2026-12-04','archive')]:
        d=load(ROOT/folder/'DELIVERY_PROVENANCE.json')
        assert sha(ROOT/d[name])==d.get('archive_sha256',d.get('sha256'))
    for folder in ['V4_SHAREABLE_RESEARCH_2026-12-04','V4_SHAREABLE_RESEARCH_v0_2_2026-12-04']:
        for k,v in load(ROOT/folder/'MANIFEST.json').items():assert sha(ROOT/folder/k)==v,(folder,k)
    assert sha(ROOT/'V4_RELEASE_PAPER_PREPARATION_2026-12-04/METHODS_RESULTS_v0_1.md')==p['draft_sha256']
    return {'original_files':len(m['files']),'master_and_c216':h,'packages_archives_and_draft_preserved':True}
def regverify():
    r=load(OUT/'REGISTRATION.json')
    for n,h in r['design'].items():assert sha(OUT/n)==h,('design changed',n)
    for n,h in r['api'].items():assert sha(PKG/n)==h,('API changed',n)
    return r

class Grid:
    def __init__(self,cwt,band):
        f=cwt['freqs_full'];order=np.argsort(f);sf=f[order]
        self.bins=np.arange(band[0],band[1]+1)
        lo=max(0,np.searchsorted(sf,self.bins.min())-1)
        hi=min(len(f),np.searchsorted(sf,self.bins.max(),side='right')+1)
        indices=np.sort(order[lo:hi]);assert np.array_equal(indices,np.arange(indices[0],indices[-1]+1))
        self.ids=indices;self.freqs=f[indices];self.n=cwt['W'].shape[1]
        self.scales=cwt['scales'];self.dj=cwt['dj'];self.dt=cwt['dt']
        q=.6/(self.dj*2)
        self.kernel=np.r_[q%1,np.ones(int(2*round(q)-1)),q%1];self.kernel/=self.kernel.sum()
        h=len(self.kernel)//2
        self.lo=max(0,int(indices[0])-h);self.hi=min(len(f),int(indices[-1])+h+1)
        self.offset=int(indices[0])-self.lo;self.size=len(indices)
        nfft=2**int(np.ceil(np.log2(self.n)));self.nfft=nfft
        k=np.arange(1,nfft//2+1)*(2*np.pi/nfft);k=np.r_[0.,k,-k[-2::-1]]
        self.gauss=np.exp(-.5*(self.scales[self.lo:self.hi,None]/self.dt)**2*k[None,:]**2)
        self.sinv=1/self.scales[self.lo:self.hi,None]
        eye=np.eye(len(indices))
        self.weights=np.array([np.interp(self.bins,self.freqs[::-1],v[::-1]).mean() for v in eye])
        assert abs(self.weights.sum()-1)<1e-14
        assert ((1/self.freqs)[:,None]<=cwt['coi'][None,FS:-FS]).all()
    def smooth(self,a,b,auto=False):
        v=self.sinv*(np.abs(a)**2 if auto else a*b.conj())
        if auto:
            F=fft.rfft(v,n=self.nfft,axis=1,workers=1)
            F*=self.gauss[:,:F.shape[1]]
            t=fft.irfft(F,n=self.nfft,axis=1,workers=1)[:,:self.n]
        else:
            F=fft.fft(v,n=self.nfft,axis=1,workers=1)
            F*=self.gauss
            t=fft.ifft(F,n=self.nfft,axis=1,workers=1)[:,:self.n]
        result=signal.convolve2d(t,self.kernel[:,None],mode='same')
        return np.ascontiguousarray(result[self.offset:self.offset+self.size])
    def feature(self,cwt,x):
        w=np.ascontiguousarray(cwt['W'][self.lo:self.hi])
        a=x[FS:-FS].reshape(-1,FS).copy();a-=a.mean(1,keepdims=True)
        f=np.fft.rfft(a*signal.windows.hann(FS,sym=False),axis=1)[:,self.bins]
        return {'w':w,'auto':self.smooth(w,w,True),'fft':f}
    def partial_setup(self,x,z):
        cross=self.smooth(x['w'],z['w'])
        power=x['auto']-abs(cross)**2/z['auto']
        Z=z['fft'];X=x['fft']
        fr=X-Z*np.sum(Z.conj()*X,axis=0,keepdims=True)/np.sum(abs(Z)**2,axis=0,keepdims=True)
        return {'cross':cross,'power':power,'fft':fr}
    def pair_score(self,x,y,z,px,py):
        xy=self.smooth(x['w'],y['w'])
        cross=xy-px['cross']*py['cross'].conj()/z['auto']
        den=px['power']*py['power']
        values=abs(cross[:,FS:-FS])**2/den[:,FS:-FS]
        assert np.isfinite(values).all() and (px['power'][:,FS:-FS]>1e-12*x['auto'][:,FS:-FS]).all()
        assert (py['power'][:,FS:-FS]>1e-12*y['auto'][:,FS:-FS]).all()
        wave=float(self.weights@np.clip(values,0,1).mean(1))
        X=px['fft'];Y=py['fft']
        fourier=float((abs(np.sum(X.conj()*Y,axis=0))**2/(np.sum(abs(X)**2,axis=0)*np.sum(abs(Y)**2,axis=0))).mean())
        return fourier,wave

def register():
    checks=preserved()
    assert load(OUT/'VALIDATION.json')['status']=='PASS'
    design={n:sha(OUT/n) for n in ['PROTOCOL.md','SENSITIVITY_PLAN.md','analysis.py']}
    api={str(p.relative_to(PKG)).replace('\\','/'):sha(p) for p in (PKG/'src/brain_emg').rglob('*.py')}
    expected={'date':'2026-12-05','seeds':SEEDS,'durations':DURATIONS,'family_size':288,
              'training_permutations':TRAIN,'check_permutations':CHECK,'design':design,'api':api,
              'preserved':checks,'new_neural_simulations':0,'new_fits':0,'human_data_used':False,
              'unit':'mean over 12 paired source/readout trials; cohort-level tests, not per-seed detection counts'}
    p=OUT/'REGISTRATION.json'
    if p.exists():assert load(p)==expected
    else:save(p,expected)
    print('REGISTERED_COMMON_NULL_DESIGN',flush=True)

def prepare():
    regverify();(OUT/'inputs').mkdir(exist_ok=True);records=[]
    for seed in SEEDS:
        p=ROOT/'V4_PMRF_DURATION_2026-12-02'/f'INPUT_{seed}_T120.npz'
        with np.load(p) as z:
            a={s:signal.resample_poly(z[s.lower()+'_ref'],1,4) for s in SOURCES}
        dest=OUT/'inputs'/f'refs_{seed}.npz';np.savez_compressed(dest,**a)
        records.append({'source':str(p.relative_to(ROOT)).replace('\\','/'),'source_sha256':sha(p),'file':str(dest.relative_to(OUT)).replace('\\','/'),'sha256':sha(dest)})
    index=load(ROOT/'V4_THREE_MODEL_BENCHMARK_2026-12-04/TRIAL_INDEX.json')
    for r in index:
        p=ROOT/r['file'];assert sha(p)==r['sha256']
        with np.load(p) as z:
            raw=signal.sosfiltfilt(signal.butter(4,[5,180],fs=1000,btype='bandpass',output='sos'),z['emg_physical'])
        dest=OUT/'inputs'/f"readout_{r['model']}_{r['seed']}_{r['condition']}.npz"
        np.savez_compressed(dest,interference=signal.resample_poly(raw,1,4),rectified=signal.resample_poly(abs(raw),1,4))
        records.append({'source':str(p.relative_to(ROOT)).replace('\\','/'),'source_sha256':sha(p),'file':str(dest.relative_to(OUT)).replace('\\','/'),'sha256':sha(dest)})
    save(OUT/'INPUTS.json',records)
    rng=np.random.default_rng(np.random.SeedSequence([20261205,99001]))
    permutations=np.array([rng.permutation(12) for _ in range(TRAIN+CHECK)],dtype=np.int16)
    np.save(OUT/'PERMUTATIONS.npy',permutations)
    save(OUT/'INPUT_LOCK.json',{'inputs':sha(OUT/'INPUTS.json'),'permutations':sha(OUT/'PERMUTATIONS.npy')})
    print('PREPARED_SAVED_INPUTS',len(records),flush=True)

def validate():
    rng=np.random.default_rng(20261205);checks=[]
    for T in [20,110]:
        x,z,y=rng.normal(size=(3,T*FS));y=.4*x+.3*z+y
        cw=[prepare_wavelet(v-v.mean(),fs=FS) for v in [x,z,y]]
        for source,band in BANDS.items():
            g=Grid(cw[0],band);X,Z,Y=[g.feature(c,v) for c,v in zip(cw,[x,z,y])]
            fx,w=g.pair_score(X,Y,Z,g.partial_setup(X,Z),g.partial_setup(Y,Z))
            public=band_summary(partial_from_cached(*cw),band_hz=band,start_s=1,stop_s=T-1)
            oldf=fourier_band_coherence(x,y,conditioning=z,fs=FS,band_hz=band,start_s=1,stop_s=T-1)
            assert abs(w-public)<1e-11 and abs(fx-oldf)<1e-12,(T,source,w,public,fx,oldf)
            checks.append({'duration':T,'source':source,'wavelet_abs_error':abs(w-public),'Fourier_abs_error':abs(fx-oldf)})
    # Actual cross-seed source/reference pairing, checked before calibration.
    with np.load(ROOT/'V4_PMRF_DURATION_2026-12-02/INPUT_78_T120.npz') as d:
        crossrefs={s:signal.resample_poly(d[s.lower()+'_ref'],1,4) for s in SOURCES}
    with np.load(ROOT/'V4_PMRF_DURATION_2026-12-02/INPUT_65_T120.npz') as d:
        ownrefs={s:signal.resample_poly(d[s.lower()+'_ref'],1,4) for s in SOURCES}
    record=next(r for r in load(ROOT/'V4_THREE_MODEL_BENCHMARK_2026-12-04/TRIAL_INDEX.json') if r['model']=='c216' and r['seed']==65 and r['condition']=='both')
    with np.load(ROOT/record['file']) as d:
        raw=signal.sosfiltfilt(signal.butter(4,[5,180],fs=1000,btype='bandpass',output='sos'),d['emg_physical'])
    yall=signal.resample_poly(raw,1,4)
    for T in [20,110]:
        a=4*FS;b=a+T*FS
        for source,band in BANDS.items():
            other='PMRF' if source=='M1' else 'M1'
            x=crossrefs[source][a:b];z=ownrefs[other][a:b];y=yall[a:b]
            cw=[prepare_wavelet(v-v.mean(),fs=FS) for v in [x,z,y]]
            g=Grid(cw[0],band);X,Z,Y=[g.feature(c,v) for c,v in zip(cw,[x,z,y])]
            fx,w=g.pair_score(X,Y,Z,g.partial_setup(X,Z),g.partial_setup(Y,Z))
            public=band_summary(partial_from_cached(*cw),band_hz=band,start_s=1,stop_s=T-1)
            oldf=fourier_band_coherence(x,y,conditioning=z,fs=FS,band_hz=band,start_s=1,stop_s=T-1)
            assert abs(w-public)<1e-11 and abs(fx-oldf)<1e-12
            checks.append({'duration':T,'source':source,'actual_cross_seed_78_vs65':True,'wavelet_abs_error':abs(w-public),'Fourier_abs_error':abs(fx-oldf)})
    save(OUT/'VALIDATION.json',{'status':'PASS','checks':checks,'optimized_math':'same Gaussian, padding, complex cross spectrum, boxcar; exact required scale halo'})
    print('OPTIMIZED_SMOOTHING_AND_ESTIMANDS_VERIFIED',checks,flush=True)

def job(task,replay=False):
    T,j=task;regverify();seed=SEEDS[j]
    dest=OUT/'scores'/f'scores_T{T}_seed{seed}.npz';meta=dest.with_suffix('.json')
    if dest.exists() and not replay:
        assert sha(dest)==load(meta)['sha256'];return load(meta)
    started=time.perf_counter();a=4*FS;b=a+T*FS
    refs={};features={};grids={};other_features={}
    for s in SOURCES:
        for i,si in enumerate(SEEDS):
            with np.load(OUT/'inputs'/f'refs_{si}.npz') as d:x=d[s][a:b]
            cwt=prepare_wavelet(x-x.mean(),fs=FS)
            if s not in grids:grids[s]=Grid(cwt,BANDS[s])
            features[s,i]=grids[s].feature(cwt,x)
            if i==j:
                other='PMRF' if s=='M1' else 'M1'
                if other not in grids:grids[other]=Grid(cwt,BANDS[other])
                other_features[other]=grids[other].feature(cwt,x)
    setup={}
    for s in SOURCES:
        g=grids[s];z=other_features[s]
        setup[s]=[g.partial_setup(features[s,i],z) for i in range(12)]
    scores=np.empty((3,4,2,2,12,2))
    for mi,model in enumerate(MODELS):
        for ci,condition in enumerate(CONDS):
            with np.load(OUT/'inputs'/f'readout_{model}_{seed}_{condition}.npz') as d:
                observed={r:d[r][a:b] for r in READOUTS}
            for ri,r in enumerate(READOUTS):
                y=observed[r];cwt=prepare_wavelet(y-y.mean(),fs=FS)
                for si,s in enumerate(SOURCES):
                    g=grids[s];yf=g.feature(cwt,y);zf=other_features[s];py=g.partial_setup(yf,zf)
                    for i in range(12):
                        scores[mi,ci,ri,si,i]=g.pair_score(features[s,i],yf,zf,setup[s][i],py)
    assert np.isfinite(scores).all() and scores.min()>=0 and scores.max()<=1+1e-12
    if replay:
        with np.load(dest) as old:err=float(np.max(abs(scores-old['scores'])))
        assert err<1e-12
        result={'duration':T,'readout_seed':seed,'replay_max_abs_error':err}
        save(OUT/'SCORE_REPLAY.json',result);print('SCORE_REPLAY_PASSED',result,flush=True);return result
    np.savez_compressed(dest,scores=scores)
    record={'duration':T,'readout_seed':seed,'sha256':sha(dest),'elapsed_s':time.perf_counter()-started}
    save(meta,record);print('SCORE_MATRIX_COLUMN_COMPLETE',T,seed,round(record['elapsed_s'],1),flush=True)
    return record

def run(workers):
    regverify();(OUT/'scores').mkdir(exist_ok=True)
    lock=load(OUT/'INPUT_LOCK.json')
    assert sha(OUT/'INPUTS.json')==lock['inputs']
    for r in load(OUT/'INPUTS.json'):assert sha(OUT/r['file'])==r['sha256'],r['file']
    records=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        fs=[pool.submit(job,(T,j)) for T in DURATIONS for j in range(12)]
        for f in as_completed(fs):records.append(f.result())
    save(OUT/'SCORE_INDEX.json',sorted(records,key=lambda r:(r['duration'],r['readout_seed'])))
    preserved();print('ALL_36_MATRIX_COLUMNS_COMPLETE',flush=True)

def holm(p):
    p=np.asarray(p);order=np.argsort(p,axis=0)
    ranked=np.take_along_axis(p,order,axis=0)
    adjusted=np.minimum(1,np.maximum.accumulate(ranked*(len(p)-np.arange(len(p))).reshape((-1,)+(1,)*(p.ndim-1)),axis=0))
    out=np.empty_like(p);np.put_along_axis(out,order,adjusted,axis=0);return out
def ci(k,n):
    return [float(stats.beta.ppf(.025,k,n-k+1)) if k else 0.,float(stats.beta.ppf(.975,k+1,n-k)) if k<n else 1.]

def infer():
    regverify();lock=load(OUT/'INPUT_LOCK.json')
    assert sha(OUT/'PERMUTATIONS.npy')==lock['permutations']
    permutations=np.load(OUT/'PERMUTATIONS.npy');assert permutations.shape==(TRAIN+CHECK,12)
    scores=[];labels=[]
    for T in DURATIONS:
        columns=[]
        for seed in SEEDS:
            p=OUT/'scores'/f'scores_T{T}_seed{seed}.npz';assert sha(p)==load(p.with_suffix('.json'))['sha256']
            with np.load(p) as z:columns.append(z['scores'])
        allscores=np.stack(columns,axis=-2)
        # model,condition,readout,source,source_seed,readout_seed,method
        for mi,m in enumerate(MODELS):
            for ci0,c in enumerate(CONDS):
                for ri,r in enumerate(READOUTS):
                    for si,s in enumerate(SOURCES):
                        for ki,method in enumerate(['Fourier','wavelet']):
                            scores.append(allscores[mi,ci0,ri,si,:,:,ki])
                            labels.append({'nominal_s':T,'effective_s':T-2,'model':m,'condition':c,'readout':r,'source':s,'method':method,
                                           'source_present':c in (['m1','both'] if s=='M1' else ['pmrf','both'])})
    M=np.asarray(scores);assert M.shape==(288,12,12)
    diag=np.diagonal(M,axis1=1,axis2=2);observed=diag.mean(1)
    null=M[:,permutations,np.arange(12)].mean(2)
    training=null[:,:TRAIN];validation=null[:,TRAIN:]
    p=(1+(training>=observed[:,None]).sum(1))/(TRAIN+1)
    corrected=holm(p)
    vp=np.array([(1+TRAIN-np.searchsorted(np.sort(a),b,side='left'))/(TRAIN+1) for a,b in zip(training,validation)])
    adjvalidation=holm(vp)
    rng=np.random.default_rng(np.random.SeedSequence([20261205,99002]));ix=rng.integers(0,12,(5000,12));rows=[];cal=[]
    for k,label in enumerate(labels):
        excess=diag[k]-M[k].mean(axis=0)
        bounds=np.quantile(excess[ix].mean(1),[.025,.975])
        sd=float(training[k].std(ddof=1))
        rows.append({**label,'cohort_n_seeds':12,'observed_mean':float(observed[k]),'null_mean':float(M[k].mean()),'training_null_mean':float(training[k].mean()),
             'excess':float(observed[k]-M[k].mean()),'standardized_excess':float((observed[k]-M[k].mean())/sd),
             'paired_excess_ci025':float(bounds[0]),'paired_excess_ci975':float(bounds[1]),
             'p_nominal':float(p[k]),'p_Holm288':float(corrected[k]),'reject_Holm288':bool(corrected[k]<=.05)})
        n=int((vp[k]<=.05).sum());lo,hi=ci(n,CHECK)
        cal.append({**label,'check_draws':CHECK,'nominal_rejections':n,'nominal_FPR':n/CHECK,'ci025':lo,'ci975':hi,
                    'global_corrected_rejections':int((adjvalidation[k]<=.05).sum())})
    actual=[r for r in rows if not r['source_present']]
    rejected=[r for r in actual if r['reject_Holm288']]
    n=int((adjvalidation<=.05).any(0).sum());lo,hi=ci(n,CHECK)
    result={'status':'COMPLETE','unit':'cohort mean over 12 seeds; not per-seed detection rate or power',
       'primary_tests':288,'Holm_family':'all windows/profiles/conditions/readouts/sources/methods together',
       'source_absent_tests':len(actual),'source_absent_rejections':len(rejected),'source_absent_rejection_rows':rejected,
       'conditional_random_label_global_FWER':{'rejections':n,'draws':CHECK,'rate':n/CHECK,'ci025':lo,'ci975':hi},
       'source_present_rejections':{method:sum(r['reject_Holm288'] for r in rows if r['source_present'] and r['method']==method) for method in ['Fourier','wavelet']},
       'raw_magnitudes_not_sensitivity_ranking':True,'attenuation_regions_hypothesis':'planned, not tested here',
       'new_neural_simulations':0,'new_fits':0,'human_data_used':False,'preserved':preserved()}
    csvsave(OUT/'COMPARISON.csv',rows);csvsave(OUT/'NULL_CALIBRATION.csv',cal)
    np.savez_compressed(OUT/'INFERENCE_ARRAYS.npz',matrices=M,observed=observed,training=training,validation=validation,check_p=vp,check_p_Holm288=adjvalidation)
    save(OUT/'SUMMARY.json',result)
    print('COMMON_NULL_INFERENCE_COMPLETE',result,flush=True)

def plots():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rows=list(csv.DictReader((OUT/'COMPARISON.csv').open()))
    colors={'Fourier':'#287da5','wavelet':'#e48b24'}
    fig,axes=plt.subplots(2,2,figsize=(11,7),sharey=True,layout='constrained')
    for ai,s in enumerate(SOURCES):
        for ri,r in enumerate(READOUTS):
            ax=axes[ai,ri];x=np.arange(3)
            for ki,method in enumerate(colors):
                a=[next(q for q in rows if q['nominal_s']=='110' and q['model']==m and q['condition']=='both' and q['readout']==r and q['source']==s and q['method']==method) for m in MODELS]
                values=[-np.log10(float(q['p_Holm288'])) for q in a]
                ax.bar(x+(ki-.5)*.34,values,.32,color=colors[method],label=method)
            ax.axhline(-np.log10(.05),color='black',ls='--',lw=1)
            ax.set_xticks(x,MODELS);ax.set_title(s+' / '+r);ax.grid(axis='y',alpha=.15);ax.set_axisbelow(True)
            if ri==0:ax.set_ylabel('-log10(corrected p)')
    axes[0,1].legend();fig.suptitle('Fourier vs wavelet: paired cohort of 12 seeds, both sources\\n108 s common interior; global Holm correction over 288 tests',fontsize=12)
    fig.savefig(OUT/'01_COMPARACAO_NULOS_COMUNS.png',dpi=300);plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
    for ax,s in zip(axes,SOURCES):
        for mi,m in enumerate(MODELS):
            for method in colors:
                selected=[next(q for q in rows if q['nominal_s']==str(T) and q['model']==m and q['condition']=='both' and q['readout']=='interference' and q['source']==s and q['method']==method) for T in DURATIONS]
                ax.plot([18,48,108],[float(q['standardized_excess']) for q in selected],marker='o',ls=['-','--',':'][mi],color=colors[method],label=m+' / '+method)
        ax.set_title(s+' in interference EMG');ax.set_xlabel('Effective duration (s)');ax.set_ylabel('Excess / permutation-null SD');ax.axhline(0,color='gray',lw=.7);ax.grid(alpha=.15)
    axes[1].legend(fontsize=8);fig.suptitle('Null-standardized association, not a direct power comparison',fontsize=12)
    fig.savefig(OUT/'02_DURACAO_E_ASSOCIACAO.png',dpi=300);plt.close(fig)
    d=load(OUT/'SUMMARY.json');fig,axes=plt.subplots(1,2,figsize=(10.5,4.5),layout='constrained')
    for ki,method in enumerate(colors):
        a=[q for q in rows if q['method']==method and q['source_present']=='False']
        n=sum(q['reject_Holm288']=='True' for q in a)
        axes[0].bar(ki,n,color=colors[method]);axes[0].text(ki,n+.08,str(n)+' / '+str(len(a)),ha='center')
    axes[0].set_xticks([0,1],list(colors));axes[0].set_ylim(0,max(2,axes[0].get_ylim()[1]));axes[0].set_ylabel('Absent-source rejections');axes[0].set_title('Observed negative controls')
    c=d['conditional_random_label_global_FWER'];v=c['rate']
    axes[1].errorbar([0],[v*100],yerr=[[100*(v-c['ci025'])],[100*(c['ci975']-v)]],fmt='o',capsize=5,color='#287da5')
    axes[1].axhline(5,ls='--',color='black',label='5% reference');axes[1].set_xlim(-1,1);axes[1].set_ylim(0,max(6,c['ci975']*110))
    axes[1].set_xticks([0],['All 288 tests']);axes[1].set_ylabel('Conditional family rejection rate (%)');axes[1].set_title('8192 held-out label permutations');axes[1].legend(fontsize=8)
    fig.suptitle('False-positive checks are conditional to these saved score matrices',fontsize=12)
    fig.savefig(OUT/'03_CONTROLES_NEGATIVOS.png',dpi=300);plt.close(fig)
    print('FIGURES_SAVED',flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('action',choices=['validate','register','prepare','run','infer','plot','replay']);p.add_argument('--workers',type=int,default=2);a=p.parse_args()
    if a.action=='validate':validate()
    elif a.action=='register':register()
    elif a.action=='prepare':prepare()
    elif a.action=='run':run(a.workers)
    elif a.action=='infer':infer()
    elif a.action=='plot':plots()
    elif a.action=='replay':job((20,0),True)
if __name__=='__main__':main()
