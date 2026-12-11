from pathlib import Path
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import sys,csv,json,hashlib,numpy as np
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P));from exact_sign import pvalues,holm
def nt(x):return str(int(x)) if float(x).is_integer() else str(x)
def reconstruct():
    rows=list(csv.DictReader((P/'ALL_240_TESTS.csv').open(encoding='utf-8')));V=[];cache={}
    for r in rows:
        f=int(r['frequency_Hz']);T=float(r['effective_s'])+2;key=(f,T)
        if key not in cache:
            with np.load(P/'scores'/f'{f}_{nt(T)}.npz') as z:cache[key]=(z['matched'].copy(),z['disconnected'].copy())
        A,N=cache[key];k=['focused','broad'].index(r['scope'])
        def delta(cond):
            if cond in ['association','on_minus_disconnected']:return A[0,:,k]-N[:,k]
            c=['base','loss2p5','loss5','sham'].index(cond);return A[0,:,k]-A[c,:,k]
        d=delta(r['condition'])
        v=d[0]-d[1] if r['kind']=='direct_method' else d[['Fourier_Hann','Morlet_matched'].index(r['method'])]
        V.append(v)
    return rows,np.array(V)
def main():
    mf=P/'MANIFEST.json'
    if mf.exists():
        for n,h in json.loads(mf.read_text()).items():assert hashlib.sha256((P/n).read_bytes()).hexdigest()==h,n
    rows,V=reconstruct()
    with np.load(P/'INFERENCE_VECTORS.npz') as z:assert np.array_equal(V,z['vectors']);two=z['two_sided']
    p=np.concatenate([pvalues(V[i:i+64],two[i:i+64]) for i in range(0,len(V),64)]);q=holm(p)
    assert np.array_equal(p,[float(r['p_exact']) for r in rows]);assert np.array_equal(q,[float(r['p_Holm240']) for r in rows])
    print(json.dumps({'status':'PASS','tests_reconstructed':240,'exact_p_and_Holm_reproduced':True,'upstream_or_human_data_required':False}))
if __name__=='__main__':main()
