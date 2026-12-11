from pathlib import Path
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import sys,time,numpy as np
from scipy import signal
from concurrent.futures import ProcessPoolExecutor,as_completed
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P));import adapter as E
METHODS=['Fourier_Hann','Morlet_matched'];SCOPES=['focused','broad']
def bins(f):return np.arange(13,30) if f==20 else np.arange(30,50)
def centers(U):
    c=np.arange(int(U))+.5
    if U==4.5:c=np.r_[c,4.]
    return np.round(500+500*c).astype(int)
def allcenters():return np.r_[centers(108),centers(4.5)[-1]]
def weights():
    m=E.load(P/'MATCHING.json');sigma=m['gaussian_sigma_s'];half=int(np.ceil(6*sigma*500));lags=np.arange(-half,half+1);w=np.exp(-.5*(lags/(500*sigma))**2)
    h=np.zeros_like(w);ix=(lags>=-250)&(lags<250);h[ix]=signal.windows.hann(500,sym=False)
    return lags,np.array([h/h.sum(),w/w.sum()])
def coefficients(x,frequencies):
    x=x-x.mean();c=allcenters();lags,W=weights();frames=x[c[:,None]+lags[None,:]]
    kernels=W[:,:,None]*np.exp(-2j*np.pi*lags[:,None]*frequencies[None,:]/500)[None,:,:]
    z=np.stack([frames@kernels[i] for i in range(2)])
    # Independent convolution of the Morlet atoms for ALL frequencies.
    K=W[1][None,:]*np.exp(2j*np.pi*frequencies[:,None]*lags[None,:]/500)
    conv=signal.fftconvolve(x[None,:],K,mode='full',axes=-1)[:,c+len(lags)//2].T
    err=float(abs(z[1]-conv).max());scale=float(abs(z[1]).max());rel=err/scale if scale else 0.;assert rel<1e-10,(err,rel)
    return z,err,rel
def feature_job(task):
    seed,f=task;E.verify();dest=P/'features'/f'{seed}_{f}.npz';meta=dest.with_suffix('.json')
    if dest.exists():assert E.sha(dest)==E.load(meta)['sha256'];return E.load(meta)
    start=time.perf_counter();fr=bins(f);Z=np.full((2,5,2,len(allcenters()),len(fr)),np.nan+0j);inputs=[];errors=[]
    for pi,pool in enumerate(['B','A']):
        for c in ([0,1,2,4] if seed in E.CAL else [0,1,2,3,4]):
            file=E.path(seed,pool,f,c)
            with np.load(file) as d:x=d['interference'][2000:57000].copy()
            assert len(x)==55000;z,err,rel=coefficients(x,fr);Z[pi,c]=z;errors.append([err,rel]);inputs.append({'file':file.relative_to(E.ROOT).as_posix(),'sha256':E.sha(file)})
    np.savez_compressed(dest,coefficients=Z,frequencies=fr,centers=allcenters())
    row={'seed':seed,'frequency_Hz':f,'sha256':E.sha(dest),'inputs':inputs,'maximum_Gaussian_Fourier_Morlet_abs_error':max(x[0] for x in errors),'maximum_relative_error':max(x[1] for x in errors),'elapsed_s':time.perf_counter()-start};E.save(meta,row);print('MATCHED_FEATURES',seed,f,round(row['elapsed_s'],1),flush=True);return row
def msc(x,y,ix):
    a=x[:,ix];b=y[:,ix];cross=np.mean(a.conj()*b,axis=1);xx=np.mean(abs(a)**2,axis=1);yy=np.mean(abs(b)**2,axis=1);den=xx*yy
    assert (den>0).all();v=abs(cross)**2/den;assert np.isfinite(v).all() and v.max()<1+1e-12
    return np.clip(v,0,1)
def score(f,T):
    fr=bins(f);C=allcenters();ix=np.array([int(np.flatnonzero(C==v)[0]) for v in centers(T-2)]);masks=[(fr>=f-1)&(fr<=f+1),np.ones(len(fr),bool)]
    A=np.empty((4,2,2,30));N=np.empty((2,2,30));O=np.empty_like(N);AS=np.empty((4,2,30,len(fr)));NS=np.empty((2,30,len(fr)));OS=np.empty_like(NS);cal=np.empty((3,2,2,6))
    F={}
    for s in E.CAL+E.SEEDS:
        file=P/'features'/f'{s}_{f}.npz';assert E.sha(file)==E.load(file.with_suffix('.json'))['sha256']
        with np.load(file) as d:F[s]=d['coefficients'].copy()
    for j,s in enumerate(E.SEEDS):
        Z=F[s]
        for c in range(4):
            v=msc(Z[0,c],Z[1,c],ix);AS[c,:,j]=v
            for k,mask in enumerate(masks):A[c,:,k,j]=v[:,mask].mean(1)
        for name,cL in [('disconnected',0),('complete_off',4)]:
            v=msc(Z[0,cL],Z[1,4],ix)
            if name=='disconnected':NS[:,j]=v
            else:OS[:,j]=v
            for k,mask in enumerate(masks):
                if name=='disconnected':N[:,k,j]=v[:,mask].mean(1)
                else:O[:,k,j]=v[:,mask].mean(1)
    for c in range(3):
        j=0
        for t in E.CAL:
            for s in E.CAL:
                if s==t:continue
                v=msc(F[s][0,c],F[t][1,4],ix)
                for k,mask in enumerate(masks):cal[c,:,k,j]=v[:,mask].mean(1)
                j+=1
    for k,scope in enumerate(SCOPES):
        base=E.OLD if f==20 else E.UP
        with np.load(base/'scores'/f'EMG_EMG_{scope}_{f}_{T}.npz') as d:
            assert np.allclose(A[:,0,k],d['matched'][:,0,0],rtol=0,atol=1e-11)
            assert np.allclose(N[0,k],d['disconnected'][0,0],rtol=0,atol=1e-11)
    dest=P/'scores'/f'{f}_{T}.npz';np.savez_compressed(dest,matched=A,disconnected=N,complete_off=O,matched_spectra=AS,disconnected_spectra=NS,off_spectra=OS,calibration_scores=cal,frequencies=fr,center_indices=ix)
    row={'frequency_Hz':f,'buffered_s':T,'effective_s':T-2,'sha256':E.sha(dest),'old_Fourier_parity':True};E.save(dest.with_suffix('.json'),row);print('MATCHED_SCORES',f,T,flush=True);return row
def main():
    E.verify()
    for n in ['features','scores']:(P/n).mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=2) as pool:rows=[z.result() for z in as_completed([pool.submit(feature_job,(s,f)) for s in E.CAL+E.SEEDS for f in E.FREQ])]
    E.save(P/'FEATURE_INDEX.json',rows);scores=[score(f,T) for f in E.FREQ for T in E.TIMES];E.save(P/'SCORE_INDEX.json',scores)
    print('ALL_MATCHED_SCORES_COMPLETE',flush=True)
if __name__=='__main__':main()
