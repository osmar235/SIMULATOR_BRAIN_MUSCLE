"""Spectral reanalysis only. Run from the checkout using an existing Python environment."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[k]='3'
from pathlib import Path
import hashlib,zipfile,time,json,sys,platform
import numpy as np
import pandas as pd
from math import comb
from pathlib import Path
import sys,hashlib
R=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError("Use Python without -O")
if len(sys.argv)!=2:sys.exit('Pass the path of a fresh output directory')
P=Path(sys.argv[1]).resolve()
P.mkdir(parents=True,exist_ok=False)
def check(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
sums=R.parent/'SHA256SUMS.txt'
if sums.exists():
    for line in sums.read_text().splitlines():
        h,n=line.split('  ',1)
        assert check(R.parent/n)==h,n
bins=np.r_[8:14,98:104]
def fft(x,fs):
    x=x.reshape(*x.shape[:-1],60,fs).astype(float)
    return np.fft.rfft((x-x.mean(-1,keepdims=True))*np.hanning(fs+1)[:-1],axis=-1)[...,bins]
def spectral_data():
    X=[];refs=[]
    for i in range(1,25):
        p=R/f'pair{i:02}.npz';check(p)
        with np.load(p,allow_pickle=False) as data:
            r=fft(data['reference'],1000)
            for arm in 'AB':
                u,t=data[arm+'_events'].astype(int)
                assert u.min()>=0 and u.max()<72
                e=(t>=10000)&(t<310000)
                a=np.bincount(u[e]*300000+t[e]-10000,minlength=72*300000).reshape(72,300000)
                X.append(np.concatenate([fft(b,5000) for b in np.split(a,9)]))
                refs.append(r)
    x=np.ascontiguousarray(np.array(X).transpose(3,0,2,1))
    r=np.array(refs).transpose(2,0,1)
    # Cross products of past observations only. Rows are frequency, pair/condition, unit.
    return (x.conj().transpose(0,1,3,2)@x,
        np.einsum('fneu,fne->fnu',x,r.conj())/np.linalg.norm(r,axis=2)[...,None])
def factors(h,alt=False):
    assert (abs(h)>0).all()
    log=np.log(abs(h))
    phase=h/abs(h)
    axis=np.angle((phase[:,:,2]**2).sum(1))/2
    a=np.where((phase[:,:,2]*np.exp(-1j*axis[:,None])).real<0,-1,1)
    b=np.where((h[:,:,:6]*h[:,0:1,:6].conj()).sum(2).real<0,-1,1)
    sign=(b if alt else a)[:,:,None]
    c=np.exp(log.mean(1,keepdims=True)+1j*np.angle((phase*sign).sum(1,keepdims=True)))
    gain=np.exp(log.mean(2,keepdims=True)); w=gain/gain.mean(1,keepdims=True)
    res=h/(c*w*sign)
    assert np.allclose(h,c*w*sign*res,atol=0,rtol=2e-14)
    W=np.stack([np.broadcast_to((w if m&1 else 1)*(sign if m&2 else 1)*(res if m&4 else 1),h.shape) for m in range(8)],1)
    diff=(a!=b).sum(1)
    return W,c[:,0],np.minimum(diff,72-diff),np.minimum((a<0).sum(1),(a>0).sum(1))
def values(h,alt=False):
    W,c,dis,minor=factors(h,alt)
    # v indexed by bank, record, mask, endpoint. Common multiplier cancels binwise for MSC.
    p=np.zeros((len(h),48,16,2)); msc=np.zeros((len(h),48,8))
    for f in range(12):
        q=np.ascontiguousarray(W[:,:,:,f].reshape(-1,72).T)
        power=np.einsum('nub,ub->nb',C[f]@q,q.conj()).real.reshape(48,len(h),8).transpose(1,0,2)
        assert power.min()>0
        p[:,:,::2,f//6]+=power
        p[:,:,1::2,f//6]+=power*abs(c[:,f,None,None])**2
        if f<6:
            cross=(T[f]@q).reshape(48,len(h),8).transpose(1,0,2)
            msc+=abs(cross)**2/power/6
    v=np.stack([10*np.log10(p[...,0]/p[...,1]),msc.repeat(2,axis=2)],axis=-1)
    assert np.isfinite(v).all() and msc.max()<1+1e-11
    return v,dis,minor
terms=['common','weight','polarity','residual']
def stats(v):
    F=[];orders=[]
    for j in range(4):
        ds=[];phi=0
        for s in range(16):
            if s&(1<<j):continue
            x=v[:,:,s+(1<<j)]-v[:,:,s]
            phi=phi+x/(4*comb(3,s.bit_count()))
            if j==2:ds.append(x)
        F.append(phi)
        if j==2:orders=np.stack(ds,axis=2)
    F=np.stack(F,axis=2)
    err=abs(F.sum(2)-(v[:,:,15]-v[:,:,0])).max()
    assert err<1e-10
    return F,orders,err
def summarize(df,v,dis,minor,Fa):
    F,o,err=stats(v)
    out=[]
    for arm in ('A','B','BA'):
        def mean(x):
            a=x[:,::2].mean(1); b=x[:,1::2].mean(1)
            return {'A':a,'B':b,'BA':b-a}[arm]
        g=mean(F);paths=mean(o)
        d=dict(different_units=dis,minority=minor)
        for k,m in enumerate(['D','MSC']):
            for j,tag in enumerate(terms): d[m+'_'+tag]=g[:,j,k]
            for name,x in zip(('population','observer','aligned'),(0,15,11)):d[m+'_'+name]=mean(v[:,:,x,k])
            d[m+'_total']=d[m+'_observer']-d[m+'_population']
            d[m+'_order_min']=paths[:,:,k].min(1)
            d[m+'_order_max']=paths[:,:,k].max(1)
            d[m+'_alt']=mean(Fa)[:,2,k]
            d[m+'_dominant']=np.array(terms)[np.abs(g[:,:,k]).argmax(axis=1)]
            d[m+'_flip']=d[m+'_aligned']-d[m+'_observer']
            d[m+'_worst_order_seed']=np.max({'A':o[:,::2],'B':o[:,1::2],'BA':o[:,1::2]-o[:,::2]}[arm][:,:,:,k],(1,2))
        out.append(df.assign(arm=arm,**d))
    return pd.concat(out),err,F

start=time.time()
C,T=spectral_data()
meta=pd.read_csv(R/'index.csv')
H=np.concatenate([np.load(f,allow_pickle=False)['H'] for f in sorted(R.glob('bank*.npz'))])
assert H.shape==(len(meta),72,12)
res=[];er=[];raw=[];vv=[]
for l in range(0,len(H),64):
    h=H[l:l+64];df=meta.iloc[l:l+64].copy()
    v,dis,minor=values(h)
    va=v.copy()
    if (dis>0).any():va[dis>0]=values(h[dis>0],True)[0]
    assert np.max(abs(v[:,:,15]-va[:,:,15]))<1e-8
    Fa=stats(va)[0]
    frame,err,F=summarize(df,v,dis,minor,Fa)
    res.append(frame);er.append(err);raw.append(F);vv.append(v)
    if l%640==0:print(l,round(time.time()-start,1),flush=True)
a=pd.concat(res,ignore_index=True)
a.to_csv(P/'per_anatomy.csv',index=False)
meta.to_csv(P/'index.csv',index=False)
np.savez(P/'spectral_results.npz',phi=np.concatenate(raw),subsets=np.concatenate(vv))

assert max(er)<1e-10
import subprocess
subprocess.run([sys.executable,'-B',str(R/'summaries.py'),str(P)],check=True)
for n in ('grouped.csv','contrast.csv'):
    df=pd.read_csv(P/n)
    ref=pd.read_csv(R.parent/'inputs'/n)
    pd.testing.assert_frame_equal(df,ref,rtol=1e-9,atol=1e-10)
    print(n,len(df),'rows verified')
g=pd.read_csv(P/'grouped.csv').query("study=='P22' and gap==16")
c=pd.read_csv(P/'contrast.csv').query("study=='P22' and gap==16 and arm=='B'")
result=[]
for model in ['BrainEMG','MyoEqual','MyoFixed']:
    b=g.query("model==@model and arm=='B'").set_index('offset')
    x=b.loc[0];u=b.loc[[-8,8]].mean(numeric_only=True)
    a=g.query("model==@model and arm=='A' and offset==0").iloc[0]
    y=c.query("model==@model").iloc[0]
    result.append([x.MSC_population,x.MSC_observer,x.MSC_aligned,u.MSC_observer,x.MSC_polarity,u.MSC_polarity,a.MSC_polarity,y.MSC_polarity,y.MSC_polarity_10,y.MSC_polarity_90])
ref=pd.read_csv(R.parent/'tables/TableS17_1.csv').iloc[:,1:].replace('−','-',regex=True).astype(float)
np.testing.assert_allclose(np.array(result).T,ref,atol=.00050001,rtol=0)
print('Table S17 verified. Maximum Shapley closure error',max(er))
