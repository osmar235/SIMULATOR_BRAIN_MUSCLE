"""Exploratory 20 Hz estimator factorial; saved neural records only."""
from pathlib import Path
import os,sys,time,json,numpy as np
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P));import experiment as E
from scipy import fft,signal
from brain_emg._vendor import legacy_wavelet as legacy
from concurrent.futures import ProcessPoolExecutor,as_completed
OLD=E.ROOT/'V4_PURE_TONES_2026-12-05'
VARIANTS=[('legacy',6.,1/8,1.,.6,False),('dense_grid',6.,1/24,1.,.6,False),('centered_grid',6.,1/8,1.,.6,True),('time_x2',6.,1/8,2.,.6,False),('scale_half',6.,1/8,1.,.3,False),('scale_none',6.,1/8,1.,0.,False),('morlet12',12.,1/8,.5,.6,False)]
SCOPES=['focused','broad'];METRICS=['wavelet_mean','area_fraction'];FS=500

def setup(cfg):
    name,w0,dj,tf,sw,center=cfg;factor=4*np.pi/(w0+np.sqrt(2+w0*w0));s0=.002
    if center:s0=1/(factor*20)*2**(-round(np.log2(1/(factor*20*s0))/dj)*dj)
    J=int(np.ceil(np.log2(1/(factor*s0*4))/dj))
    return factor,s0,J

def cwt(x,cfg):
    _,w0,dj,_,_,_=cfg;factor,s0,J=setup(cfg)
    return legacy.compute_cwt_for_coherence(x-x.mean(),FS,fmax=140,dj=dj,s0=s0,J=J,w0=w0)

class Grid(E.E.AnalysisGrid):
    def __init__(self,C,cfg):
        # Parent selects interpolation support; custom kernel determines required halo.
        super().__init__(C,(10,45));_,w0,dj,tf,sw,_=cfg
        if sw:
            q=sw/(dj*2);kernel=np.r_[q%1,np.ones(int(2*round(q)-1)),q%1];kernel/=kernel.sum()
        else:kernel=np.ones(1)
        self.kernel=kernel;h=len(kernel)//2;self.lo=max(0,int(self.ids[0])-h);self.hi=min(len(self.scales),int(self.ids[-1])+h+1);self.offset=int(self.ids[0])-self.lo
        k=np.arange(1,self.nfft//2+1)*(2*np.pi/self.nfft);k=np.r_[0.,k,-k[-2::-1]]
        self.gauss=np.exp(-.5*(tf*self.scales[self.lo:self.hi,None]/self.dt)**2*k[None,:]**2);self.sinv=1/self.scales[self.lo:self.hi,None]
        self.scope_weights=[];self.scope_masks=[]
        for name in SCOPES:
            bins=np.arange(19,22) if name=='focused' else np.arange(13,30)
            eye=np.eye(len(self.freqs));weights=np.array([np.interp(bins,self.freqs[::-1],v[::-1]).mean() for v in eye]);assert abs(weights.sum()-1)<1e-13
            self.scope_weights.append(weights);lo,hi=(18.5,21.5) if name=='focused' else (13,30);self.scope_masks.append((self.freqs>=lo)&(self.freqs<hi))
        self.scope_masks=np.array(self.scope_masks)
    def feature(self,C,x):
        w=np.ascontiguousarray(C['W'][self.lo:self.hi]);return {'w':w,'auto':self.smooth(w,w,True)}
    def maps(self,a,b):
        cross=self.smooth(a['w'],b['w']);R=np.clip(abs(cross[:,500:-500])**2/(a['auto'][:,500:-500]*b['auto'][:,500:-500]),0,1)
        assert np.isfinite(R).all();return R
    def score(self,R,cut):
        return np.array([[float(weights@R.mean(1)),float((R[mask]>cut[mask,None]).mean())] for weights,mask in zip(self.scope_weights,self.scope_masks)])

def load(seed,side,c,T):
    pool='B' if side=='L' else 'A';key='off' if c==4 else f'f20_{E.CONDS[c]}'
    with np.load(OLD/'trials'/f'{seed}_{pool}_{key}.npz') as d:return d['interference'][2000:2000+int(T*500)].copy()

def job(task):
    vi,T=task;cfg=VARIANTS[vi];name=cfg[0];dest=P/'diagnostic'/f'{name}_{T}.npz';meta=dest.with_suffix('.json')
    if dest.exists():assert E.sha(dest)==E.load(meta)['sha256'];return E.load(meta)
    start=time.perf_counter();grid=None
    def feature(seed,side,c):
        nonlocal grid
        x=load(seed,side,c,T);C=cwt(x,cfg)
        if grid is None:grid=Grid(C,cfg)
        return grid.feature(C,x)
    L={s:feature(s,'L',0) for s in E.CAL};Y={s:feature(s,'R',4) for s in E.CAL};maps=[grid.maps(L[s],Y[t]) for t in E.CAL for s in E.CAL if s!=t]
    cut=np.quantile(np.concatenate(maps,1),.95,axis=1);cal=np.array([grid.score(R,cut) for R in maps]);del L,Y,maps
    a=np.empty((2,2,2,30));disc=np.empty((2,2,30));curves=np.empty((30,3,len(grid.freqs)));powers=np.empty((30,3,len(grid.freqs)))
    for j,s in enumerate(E.SEEDS):
        L=feature(s,'L',0);A=feature(s,'R',0);O=feature(s,'R',4);Boff=feature(s,'L',4)
        R=grid.maps(L,A);a[0,:,:,j]=grid.score(R,cut);curves[j,0]=R.mean(1)
        R=grid.maps(L,O);disc[:,:,j]=grid.score(R,cut);curves[j,1]=R.mean(1)
        curves[j,2]=grid.maps(Boff,O).mean(1);powers[j]=np.array([L['auto'][:,500:-500].mean(1),A['auto'][:,500:-500].mean(1),O['auto'][:,500:-500].mean(1)])
        del L,A,O,Boff,R
        L=feature(s,'L',3);A=feature(s,'R',3);a[1,:,:,j]=grid.score(grid.maps(L,A),cut);del L,A
    counts=grid.scope_masks.sum(1)
    if name=='legacy':
        for k,scope in enumerate(SCOPES):
            with np.load(OLD/'scores'/f'EMG_EMG_{scope}_20_{T}.npz') as d:
                assert np.allclose(a[:,k,0],d['matched'][[0,3],0,1],rtol=0,atol=1e-11)
                assert np.allclose(a[:,k,1]*counts[k],d['matched'][[0,3],0,2],rtol=0,atol=1e-11)
                assert np.allclose(disc[k,0],d['disconnected'][0,1],rtol=0,atol=1e-11)
                assert np.allclose(disc[k,1]*counts[k],d['disconnected'][0,2],rtol=0,atol=1e-11)
    np.savez_compressed(dest,matched=a,disconnected=disc,thresholds=cut,calibration_scores=cal,frequencies=grid.freqs,scale_counts=counts,scope_masks=grid.scope_masks,coherence_curves=curves,auto_power_curves=powers)
    row={'variant':name,'buffered_s':T,'effective_s':T-2,'sha256':E.sha(dest),'parameters':cfg,'elapsed_s':time.perf_counter()-start,'legacy_matches_prior':name=='legacy','scope_scale_counts':counts.tolist()};E.save(meta,row);print('DIAGNOSTIC_DONE',name,T,round(row['elapsed_s'],1),flush=True);return row

def assemble():
    vectors=[];labels=[]
    def add(v,vi,T,k,m,kind,two):
        vectors.append(v);labels.append({'arm':'EMG_EMG','scope':SCOPES[k],'frequency_Hz':20,'effective_s':T-2,'readout':'interference','kind':kind,'method_or_comparison':METRICS[m],'condition':VARIANTS[vi][0],'variant':VARIANTS[vi][0],'alternative':'two-sided' if two else 'positive','estimable':True,'analysis':'diagnostic20_exploratory'})
    for T in E.TIMES:
        with np.load(P/'diagnostic'/f'legacy_{T}.npz') as z:base=z['matched'][0]-z['disconnected']
        for vi,cfg in enumerate(VARIANTS):
            with np.load(P/'diagnostic'/f'{cfg[0]}_{T}.npz') as z:a=z['matched'].copy();n=z['disconnected'].copy()
            for k in range(2):
                for m in range(2):
                    v=a[0,k,m]-n[k,m];add(v,vi,T,k,m,'association',False);add(a[0,k,m]-a[1,k,m],vi,T,k,m,'zero_sham',True)
                    if vi:add(v-base[k,m],vi,T,k,m,'estimator_vs_legacy',True)
    assert len(vectors)==400;return np.array(vectors),labels

def main():
    E.verify();(P/'diagnostic').mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=2) as pool:rows=[f.result() for f in as_completed([pool.submit(job,(i,T)) for T in reversed(E.TIMES) for i in range(len(VARIANTS))])]
    E.save(P/'DIAGNOSTIC_INDEX.json',rows);print('ALL35_DIAGNOSTIC_JOBS_COMPLETE',flush=True)
if __name__=='__main__':main()
