"""Exact joint-sign tests by balanced half-sum counting; NumPy only."""
import numpy as np

def signs(n):
    return (2*((np.arange(1<<n,dtype=np.int64)[:,None]>>np.arange(n))&1)-1).astype(float)

def pvalues(V,two_sided):
    V=np.asarray(V,dtype=float);two_sided=np.broadcast_to(np.asarray(two_sided,bool),(len(V),))
    n=V.shape[1];h=n//2;L=V[:,:h]@signs(h).T;R=V[:,h:]@signs(n-h).T
    out=[];total=1<<n;obs=V.mean(1);tol=np.maximum(1,abs(obs))*1e-12
    for l,r,m,t,two in zip(L,R,obs,tol,two_sided):
        r.sort()
        if two and abs(m)<=t:out.append(1.);continue
        cut=(abs(m) if two else m)*n-t*n
        count=np.sum(len(r)-np.searchsorted(r,cut-l,side='left'),dtype=np.int64)
        if two:count+=np.sum(np.searchsorted(r,-cut-l,side='right'),dtype=np.int64)
        out.append(float(count/total))
    return np.array(out)

def holm(p):
    p=np.asarray(p);ix=np.argsort(p);q=np.minimum(1,np.maximum.accumulate(p[ix]*(len(p)-np.arange(len(p)))))
    out=np.empty_like(q);out[ix]=q;return out
